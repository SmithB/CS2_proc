#!/usr/bin/env python3
"""
Process CryoSat-2 SARIn L1b files (granules) into GeoParquet archive partitions, in parallel.

    python scripts/proc_CS2_archive.py --config default_args/archive_config.json \\
        [--root ROOT] [--work_root WORK] [--granules INVENTORY] \\
        [--hemispheres North South] [--years 2019 2020] [--workers 48] [--retries 1] [--retry_failed] \\
        [--limit N] [--allow_dirty]

The inventory (default {work_root}/inventory.parquet) comes from make_CS2_granule_table.py.
Each granule is processed by CS2_proc.process_L1_file with the DEMs and options of the config
file (see default_args/archive_config.json), and its POCA and swath points are written into
partitions under {work_root}/partitions (see CS2_proc.archive).  A status file per granule,
{work_root}/status/CS2/{granule_id:08d}.json, records the code commit, the L1b orbit attributes,
point counts, timings, and the partition files; granules with a status file are skipped, so
the script can be rerun to resume, or to add new granules after the inventory is updated.

The configuration is fixed on the first run ({work_root}/config.json): later runs must give
the same DEMs and options.

A granule that fails is retried --retries times at the end of the run, then recorded in
{granule_id:08d}.failed.json (with the traceback) and skipped by later runs unless
--retry_failed is given.  The partitions a failed attempt wrote are deleted, so they never
reach the archive.  build_CS2_archive.py builds a year without its failed granules and lists
them in the manifests.
"""

import argparse
import json
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed

# one thread per worker: the parallelism is across granules
for _var in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS']:
    os.environ.setdefault(_var, '1')

import pandas as pd

from CS2_proc import archive, provenance


def _attempts(work_root, granule_id):
    try:
        with open(archive.failed_file(work_root, granule_id)) as fh:
            return int(json.load(fh).get('attempts', 1))
    except (OSError, ValueError):
        return 0


def run_one(granule, work_root, config, code_commit):
    '''process one granule into partitions and write its status file; returns the status'''
    import warnings
    import numpy as np
    import CS2_proc as CS2p
    warnings.filterwarnings('ignore')
    gid = int(granule['granule_id'])
    hemisphere = archive.HEMISPHERE_DIRS[granule['hemisphere']]
    hemi_config = config[granule['hemisphere']]
    status = {'granule_id': gid, 'granule': granule['granule'], 'code_commit': code_commit,
              'attempts': _attempts(work_root, gid) + 1}
    timings = {}
    files = []
    t0 = time.perf_counter()
    try:
        path = os.path.join(granule['path'], granule['granule'])
        result = CS2p.process_L1_file(path, hemisphere, hemi_config['DEM_files'],
                                      geoid_file=hemi_config['geoid_file'], **config['options'])
        timings['process_s'] = time.perf_counter() - t0
        t1 = time.perf_counter()
        tables, dropped = archive.make_tables(result, gid, hemisphere)
        files = archive.write_tables(tables, work_root, gid, hemisphere)
        timings['write_s'] = time.perf_counter() - t1
        attrs = result['attrs']
        status.update({
            'status': 'ok',
            'abs_orbit_start': attrs.get('abs_orbit_start'), 'abs_orbit_stop': attrs.get('abs_orbit_stop'),
            'ascending_flag': attrs.get('ascending_flag'), 'cycle_number': attrs.get('cycle_number'),
            'rel_orbit_number': attrs.get('rel_orbit_number'), 'software_version': attrs.get('software_version'),
            'n_bursts': result['n_bursts'], 'n_bursts_ok': result['n_bursts_ok'],
            'messages': '; '.join(result['messages']) or None,
            'source_frame': archive.SOURCE_FRAME,
        })
        for sensor in archive.SENSORS:
            status[f'n_{sensor}'] = int(tables[sensor].num_rows) if sensor in tables else 0
            status[f'n_{sensor}_outside_region'] = int(dropped.get(sensor, 0))
            status[f'dh_frame_{sensor}'] = (float(np.mean(tables[sensor].column('dh_frame').to_numpy()))
                                            if sensor in tables else None)
        status['partition_files'] = [os.path.relpath(f, work_root) for f in files]
    except Exception:
        status['status'] = 'failed'
        status['error'] = traceback.format_exc()[-4000:]
        # partitions of a failed attempt must not reach the archive
        for f in files:
            if os.path.isfile(f):
                os.remove(f)
        status.pop('partition_files', None)
    timings['total_s'] = time.perf_counter() - t0
    status['timings'] = timings
    out = archive.status_file(work_root, gid)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    target = out if status['status'] == 'ok' else archive.failed_file(work_root, gid)
    with open(target + '.tmp', 'w') as fh:
        json.dump(status, fh, default=str)
    os.replace(target + '.tmp', target)
    if status['status'] == 'ok' and os.path.isfile(archive.failed_file(work_root, gid)):
        os.remove(archive.failed_file(work_root, gid))
    return status


def select(granules, hemispheres=None, years=None, granule_ids=None):
    g = granules[granules['exclusion_reason'].isna()]
    if hemispheres:
        g = g[g['hemisphere'].isin(hemispheres)]
    if years:
        g = g[g['year'].isin(years) | g['year_stop'].isin(years)]
    if granule_ids:
        g = g[g['granule_id'].isin(granule_ids)]
    return g


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--config', required=True,
                        help='JSON file: {"options": {...}, "North": {"DEM_files": [...], "geoid_file": null}, '
                             '"South": {...}}')
    parser.add_argument('--root', default=archive.DEFAULT_ROOT)
    parser.add_argument('--work_root', default=None, help='default: {root}_work')
    parser.add_argument('--granules', default=None, help='inventory (default: {work_root}/inventory.parquet)')
    parser.add_argument('--hemispheres', nargs='+', choices=list(archive.HEMISPHERE_DIRS))
    parser.add_argument('--years', nargs='+', type=int)
    parser.add_argument('--granule_ids', nargs='+', type=int, help='process only these granules')
    parser.add_argument('--granule_list', help='process only the granules named (one file name per line)')
    parser.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2)//2))
    parser.add_argument('--retries', type=int, default=1, help='retries of failed granules at the end of the run')
    parser.add_argument('--retry_failed', action='store_true', help='also retry granules that failed in earlier runs')
    parser.add_argument('--limit', type=int, default=None)
    parser.add_argument('--allow_dirty', action='store_true',
                        help='run from uncommitted or unpushed code (status files record the commit anyway)')
    args = parser.parse_args()

    code = provenance.require_committed(args.allow_dirty)
    print(f"code: {code['repository']} commit {code['commit']} (dirty: {code['dirty']})", flush=True)
    work_root = args.work_root or archive.default_work_root(args.root)
    with open(args.config) as fh:
        config = archive.fix_config(work_root, json.load(fh))
    granules = pd.read_parquet(args.granules or archive.inventory_path(work_root))
    granules = select(granules, args.hemispheres, args.years, args.granule_ids)
    if args.granule_list:
        with open(args.granule_list) as fh:
            names = {os.path.basename(line.split()[-1]) for line in fh if line.strip()}
        granules = granules[granules['granule'].isin(names)]
    missing_config = set(granules['hemisphere']) - set(config)
    if missing_config:
        raise SystemExit(f'the configuration has no DEMs for {sorted(missing_config)}')
    todo = [row for _, row in granules.iterrows()
            if not os.path.isfile(archive.status_file(work_root, row['granule_id']))
            and (args.retry_failed or not os.path.isfile(archive.failed_file(work_root, row['granule_id'])))]
    if args.limit:
        todo = todo[:args.limit]
    print(f"{len(todo)} granules to process ({sum(r['size_bytes'] for r in todo)/1e9:.1f} GB) "
          f"of {len(granules)} selected; {args.workers} workers", flush=True)
    if not todo:
        return
    commit = provenance.commit_string()
    t0 = time.perf_counter()
    n_ok, n_failed = 0, 0
    with ProcessPoolExecutor(args.workers) as pool:
        for attempt in range(1 + max(0, args.retries)):
            if attempt:
                todo = [row for row in todo if not os.path.isfile(archive.status_file(work_root, row['granule_id']))]
                if not todo:
                    break
                print(f'retry {attempt}: {len(todo)} failed granules', flush=True)
            futures = [pool.submit(run_one, row.to_dict(), work_root, config, commit) for row in todo]
            n_failed = 0
            for k, future in enumerate(as_completed(futures), start=1):
                s = future.result()
                if s['status'] == 'ok':
                    n_ok += 1
                else:
                    n_failed += 1
                    print(f"FAILED {s['granule']} (attempt {s['attempts']}): {s['error'].splitlines()[-1]}",
                          flush=True)
                if k % 50 == 0 or k == len(futures):
                    elapsed = time.perf_counter() - t0
                    print(f'[{k}/{len(futures)}] {n_ok} ok {n_failed} failed; {k/elapsed*3600:.0f} granules/h, '
                          f'elapsed {elapsed/60:.1f} min', flush=True)
    if n_failed:
        print(f'{n_failed} granules failed after {1 + max(0, args.retries)} attempts; see '
              f'{work_root}/status/CS2/*.failed.json (rerun with --retry_failed to try them again)', flush=True)


if __name__ == '__main__':
    main()
