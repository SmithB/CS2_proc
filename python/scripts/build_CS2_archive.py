#!/usr/bin/env python3
"""
Assemble processed CryoSat-2 partitions into the GeoParquet archive (altimetryData format).

    python scripts/build_CS2_archive.py [--root ROOT] [--work_root WORK] [--granules INVENTORY] \\
        [--sensors CS2_POCA CS2_swath] [--regions AA Arctic] [--years 2019] [--workers 4] \\
        [--keep_partitions] [--allow_incomplete] [--allow_dirty] [--docs_only]

For every sensor/region/year with partitions, this writes the optimized data file, its
granule index, and its per-cell statistics file (altimetryData.database), then
{root}/granules.parquet (the inventory plus the per-granule processing results), each
database's granule_index.parquet, a manifest.json per sensor, and {root}/README.md beside a copy
of altimetryData's database_format.md (altimetryData.readme: the databases, the time and frame
conventions, and how to read them).  --docs_only builds nothing and rewrites only the manifests
and the README.

A region/year is built only when every granule of the inventory that can have points in
it has been processed (or failed after its retries, or is excluded); --allow_incomplete
builds it anyway.  Unless --keep_partitions is given, the partitions of each built year are
deleted, so to add granules to a built year later, reprocess that year's granules into a
new work root (or keep the partitions).
"""

import argparse
import glob
import json
import os
import shutil
import time
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

from CS2_proc import archive, provenance


def extra_metadata(config, region):
    '''the archive-specific metadata written into each data file'''
    hemi = {v: k for k, v in archive.REGION_FOR_HEMISPHERE.items()}[region]
    hemi_name = {v: k for k, v in archive.HEMISPHERE_DIRS.items()}[hemi]
    return {
        'source': 'ESA CryoSat-2 SIRAL SARIn L1b, Baseline E (CS_LTA__/CS_OFFL_SIR_SIN_1B files)',
        'source_frame': archive.SOURCE_FRAME,
        'source_frame_note': archive.SOURCE_FRAME_NOTE,
        'processing': {'options': config['options'], **config.get(hemi_name, {})},
        'processing_code': 'CS2_proc (processing_commits lists the CS2_proc commits that processed the granules)',
        'CS2_proc_code_at_build': provenance.code_info(),
    }


def build_one(root, work_root, sensor, resolution, region, year, keep_partitions, granule_commits, extra):
    from altimetryData import database as db
    archive.register()
    t0 = time.perf_counter()
    out = db.build_database_file(root, sensor, resolution, region, year, work_root=work_root, extra_metadata=extra,
                                 granule_commits=granule_commits)
    t1 = time.perf_counter()
    db.build_stats(out, db.stats_path(root, sensor, resolution, region, year))
    t2 = time.perf_counter()
    if not keep_partitions:
        shutil.rmtree(db.partition_dir(work_root, sensor, resolution, region, year))
    return {'file': out, 'build_s': t1 - t0, 'stats_s': t2 - t1, 'bytes': os.path.getsize(out)}


def read_status(work_root):
    '''one row per granule with a status file (ok or failed)'''
    rows = []
    for f in glob.glob(os.path.join(work_root, 'status', 'CS2', '*.json')):
        with open(f) as fh:
            s = json.load(fh)
        if f.endswith('.failed.json'):
            err = (s.get('error') or '').strip().splitlines()[-1:]
            s = {'granule_id': s['granule_id'], 'status': 'failed', 'attempts': s.get('attempts'),
                 'code_commit': s.get('code_commit'), 'error': err[0] if err else None}
        else:
            s = {k: v for k, v in s.items() if k not in ('partition_files', 'granule', 'timings')}
        rows.append(s)
    return pd.DataFrame(rows)


def granule_table(granules, status):
    '''inventory plus processing results; status = ok, failed, excluded, or not processed'''
    table = granules.copy()
    if len(status):
        status = status.sort_values('status', key=lambda s: s != 'ok').drop_duplicates('granule_id', keep='first')
        table = table.merge(status, on='granule_id', how='left')
    if 'status' not in table:
        table['status'] = None
    table['status'] = table['status'].fillna('not processed')
    table.loc[table['exclusion_reason'].notna(), 'status'] = 'excluded'
    return table


def incomplete(table):
    '''{(region, year): granules that may have points in the year and are not processed yet}'''
    todo = table[table['status'] == 'not processed']
    out = {}
    for region, y0, y1 in zip(todo['region'], todo['year'], todo['year_stop']):
        for year in range(int(y0), int(y1) + 1):
            out[(region, year)] = out.get((region, year), 0) + 1
    return out


README_TITLE = 'CryoSat-2 SARIn POCA and swath elevations (CS2_proc, Baseline E)'


def readme_intro(config):
    code = provenance.code_info().get('commit_url') or 'commit unknown'
    options = json.dumps(config['options']) if config['options'] else 'CS2_proc defaults'
    return ('ESA CryoSat-2 SIRAL SARIn L1b files (Baseline E) processed by CS2_proc '
            f'({code}) into point-of-closest-approach elevations (CS2_POCA/native) and reduced swath elevations '
            '(CS2_swath/reduced), in the altimetryData GeoParquet format.  Reference DEMs for the phase-ambiguity '
            f"selection: North {config.get('North', {}).get('DEM_files')}, South "
            f"{config.get('South', {}).get('DEM_files')}; processing options: {options} (see each manifest).")


def readme_notes():
    return '\n'.join([
        f'* Source frame of the L1b heights: {archive.SOURCE_FRAME_NOTE}.  `h` is converted to ITRF2020; '
        '`dh_frame` is the correction.',
        '* granules.parquet lists the L1b files (one granule each, `granule_id`) with their processing status; '
        '`source_index` is the 20-Hz record (burst) of each point in its L1b file.',
        '* An L1b file that spans New Year contributes to two year files (points go by their UTC calendar year).',
        "* CS2_proc's per-file HDF5 output and tiles also have `time`, a decimal year in the convention of "
        '`decimal_year_utc` (from 2026-12-08; earlier output counted TAI seconds, 34-37 s later); the archives '
        'store only `delta_time`.',
        '* altimetryFit reads these archives with a geoIndex-file entry `"CS2_archive": {"root": ROOT, "region": '
        '"AA" or "Arctic"}` (altimetryFit.read_CS2_data).',
    ])


def write_manifest(root, sensor, resolution, table, config):
    import pyarrow.parquet as pq
    from altimetryData import database as db, provenance as ad_provenance, schema as sc, timeref
    from altimetryData.collections import REGIONS
    base = os.path.join(root, sensor, resolution)
    files = sorted(glob.glob(os.path.join(base, 'data', '*.parquet')))
    processing_commits = set()
    for f in files:
        processing_commits.update(json.loads(pq.read_metadata(f).metadata[b'altimetry_data']).get(
            'processing_commits', []))
    index = db.write_granule_index(root, sensor, resolution)
    stat_levels = {}
    for f in sorted(glob.glob(os.path.join(base, 'stats', '*_stats.parquet'))):
        levels = pq.read_table(f, columns=['level']).column('level').unique().to_pylist()
        stat_levels[os.path.basename(f)] = sorted(int(v) for v in levels)
    manifest = {
        'sensor': sensor, 'resolution': resolution, 'format_version': db.FORMAT_VERSION,
        'source': 'ESA CryoSat-2 SIRAL SARIn L1b, Baseline E',
        'data_cell_level': db.DATA_LEVEL, 'partition_cell_level': db.partition_level(sensor),
        'stat_levels': stat_levels, 'min_stat_rows': db.MIN_STAT_ROWS, 'quantum': db.QUANTUM,
        'geometry_encoding': 'GeoParquet native point (struct x, y); no latitude/longitude columns',
        'crs': {code: f"EPSG:{r['epsg']}" for code, r in REGIONS.items()},
        'geographic_frame': db.GEOGRAPHIC_FRAME,
        'source_frame': archive.SOURCE_FRAME, 'source_frame_note': archive.SOURCE_FRAME_NOTE,
        'delta_encoded': sorted(sc.DELTA_COLUMNS),
        'vertical_reference': 'WGS84 ellipsoid, ITRF2020',
        'time_reference': 'delta_time: GPS seconds since 2018-01-01T00:00:00 UTC',
        'time': timeref.time_metadata(sensor),
        'footer_statistics': sc.FOOTER_STATS,
        'processing': config,
        'code': ad_provenance.code_info(),
        'CS2_proc_code_at_build': provenance.code_info(),
        'processing_commits': sorted(processing_commits),
        'granule_index': os.path.relpath(index, base) if index else None,
        'columns': sc.column_info(sensor, resolution),
        'files': [os.path.relpath(f, base) for f in files],
        'failed_granules': [{'granule_id': int(r.granule_id), 'granule': r.granule, 'year': int(r.year),
                             'error': r.error if isinstance(getattr(r, 'error', None), str) else None}
                            for r in table[table['status'] == 'failed'].itertuples()],
        'excluded_granules': [{'granule_id': int(r.granule_id), 'granule': r.granule, 'reason': r.exclusion_reason}
                              for r in table[table['status'] == 'excluded'].itertuples()],
    }
    with open(os.path.join(base, 'manifest.json'), 'w') as fh:
        json.dump(manifest, fh, indent=2, default=str)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--root', default=archive.DEFAULT_ROOT)
    parser.add_argument('--work_root', default=None, help='default: {root}_work')
    parser.add_argument('--granules', default=None, help='inventory (default: {work_root}/inventory.parquet)')
    parser.add_argument('--sensors', nargs='+', choices=list(archive.SENSORS))
    parser.add_argument('--regions', nargs='+', choices=list(archive.REGION_FOR_HEMISPHERE.values()))
    parser.add_argument('--years', nargs='+', type=int)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--keep_partitions', action='store_true')
    parser.add_argument('--allow_incomplete', action='store_true',
                        help='build region/years even if some of their granules have not been processed')
    parser.add_argument('--allow_dirty', action='store_true', help='build from uncommitted or unpushed code')
    parser.add_argument('--docs_only', action='store_true',
                        help='build nothing: rewrite the manifests and README of the archives already built')
    args = parser.parse_args()
    archive.register()
    from altimetryData import provenance as ad_provenance

    code = provenance.require_committed(args.allow_dirty)
    ad_code = ad_provenance.require_committed(args.allow_dirty)
    print(f"CS2_proc: commit {code['commit']} (dirty: {code['dirty']}); "
          f"altimetryData: commit {ad_code['commit']} (dirty: {ad_code['dirty']})", flush=True)
    work_root = args.work_root or archive.default_work_root(args.root)
    with open(archive.config_path(work_root)) as fh:
        config = archive.normalize_config(json.load(fh))
    granules = pd.read_parquet(args.granules or archive.inventory_path(work_root))
    status = read_status(work_root)
    table = granule_table(granules, status)
    missing = incomplete(table)
    commits = {}
    if 'code_commit' in table:
        done = table[table['code_commit'].notna()]
        commits = dict(zip(done['granule_id'].astype(int), done['code_commit']))

    jobs = []
    for sensor, (resolution, _) in archive.SENSORS.items():
        if args.sensors and sensor not in args.sensors:
            continue
        for d in sorted(glob.glob(os.path.join(work_root, 'partitions', sensor, resolution, '*', '*'))):
            region, year = d.split(os.sep)[-2:]
            year = int(year)
            if (args.regions and region not in args.regions) or (args.years and year not in args.years):
                continue
            if (region, year) in missing and not args.allow_incomplete:
                print(f'skipping {sensor} {region} {year}: {missing[(region, year)]} granules not yet processed '
                      f'(building now would leave them out and delete the partitions)', flush=True)
                continue
            jobs.append((sensor, resolution, region, year))
    if args.docs_only:
        jobs = []
    print(f'{len(jobs)} archive files to build', flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        futures = {}
        for sensor, resolution, region, year in jobs:
            futures[pool.submit(build_one, args.root, work_root, sensor, resolution, region, year,
                                args.keep_partitions, commits, extra_metadata(config, region))] = \
                (sensor, region, year)
        for future, job in futures.items():
            r = future.result()
            print(f"{job}: {r['bytes']/1e6:.1f} MB, build {r['build_s']:.0f}s, stats {r['stats_s']:.0f}s", flush=True)

    os.makedirs(args.root, exist_ok=True)
    if not args.docs_only:
        out = table.drop(columns=['path'])
        out.to_parquet(os.path.join(args.root, 'granules.parquet') + '.tmp', index=False)
        os.replace(os.path.join(args.root, 'granules.parquet') + '.tmp', os.path.join(args.root, 'granules.parquet'))
    for sensor, (resolution, _) in archive.SENSORS.items():
        if os.path.isdir(os.path.join(args.root, sensor, resolution, 'data')):
            write_manifest(args.root, sensor, resolution, table, config)
    from altimetryData import readme
    out = readme.write_readme(args.root, title=README_TITLE, intro=readme_intro(config), notes=readme_notes())
    print(f'wrote {out}', flush=True)


if __name__ == '__main__':
    main()
