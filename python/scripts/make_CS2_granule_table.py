#!/usr/bin/env python3
"""
Make or update the inventory of CryoSat-2 SARIn L1b files for a GeoParquet archive.

    python scripts/make_CS2_granule_table.py [--root ROOT] [--work_root WORK] \\
        [--L1b_dirs North=/Volumes/ice3/ben/CS2_data/L1_E/North South=/Volumes/ice3/ben/CS2_data/L1_E/South]

Writes {work_root}/inventory.parquet: one row per L1b file (granule), with columns
    granule_id      frozen integer id (the granule_id column of the archive)
    granule         file name
    hemisphere      North or South (the directory the file was found in)
    region          Arctic or AA (the archive region of the hemisphere)
    path            directory holding the file
    size_bytes
    product         LTA_ or OFFL
    baseline        E001, E002, ...
    start_time, stop_time   UTC sensing start and stop, from the file name
    year            UTC year of start_time; year_stop: of stop_time
    exclusion_reason    None, or why the file is not processed

Ids are frozen: when the inventory already exists, files already in it keep their ids, and
new files get ids above the largest one (in time order).  Files that have disappeared from
the directories are kept, with exclusion_reason "file not found".  A file whose time span
lies inside the span of another file of the same hemisphere is excluded ("duplicate: inside
<other file>"), since its records repeat those of the longer file.
"""

import argparse
import os
import re

import numpy as np
import pandas as pd

from CS2_proc import archive

NAME_RE = re.compile(r'^CS_(LTA_|OFFL)_SIR_SIN_1B_(\d{8}T\d{6})_(\d{8}T\d{6})_(\w{4})\.nc$')


def scan(hemisphere, directory):
    rows = []
    with os.scandir(directory) as it:
        for entry in it:
            m = NAME_RE.match(entry.name)
            if m is None:
                continue
            rows.append({'granule': entry.name, 'hemisphere': hemisphere, 'path': directory,
                         'size_bytes': entry.stat().st_size, 'product': m.group(1), 'baseline': m.group(4),
                         'start_time': pd.Timestamp(m.group(2)), 'stop_time': pd.Timestamp(m.group(3))})
    return pd.DataFrame(rows)


def find_contained(df):
    '''{index: name of a file whose span contains the span of the file at index}, per hemisphere'''
    out = {}
    for _, g in df.groupby('hemisphere'):
        # longest first among equal starts, so a file is compared with any longer file starting earlier
        g = g.sort_values(['start_time', 'stop_time'], ascending=[True, False])
        stop_max = pd.NaT
        owner = None
        for idx, start, stop, name in zip(g.index, g['start_time'], g['stop_time'], g['granule']):
            if owner is not None and stop <= stop_max:
                out[idx] = owner
            else:
                stop_max, owner = stop, name
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--root', default=archive.DEFAULT_ROOT)
    parser.add_argument('--work_root', default=None, help='default: {root}_work')
    parser.add_argument('--L1b_dirs', nargs='+', default=[f'{k}={v}' for k, v in archive.DEFAULT_L1B_DIRS.items()],
                        help='HEMISPHERE=DIRECTORY pairs (HEMISPHERE is North or South)')
    parser.add_argument('--out', default=None, help='default: {work_root}/inventory.parquet')
    args = parser.parse_args()
    work_root = args.work_root or archive.default_work_root(args.root)
    out = args.out or archive.inventory_path(work_root)

    found = []
    for item in args.L1b_dirs:
        hemisphere, directory = item.split('=', 1)
        if hemisphere not in archive.HEMISPHERE_DIRS:
            raise SystemExit(f'unknown hemisphere {hemisphere} (use North or South)')
        df = scan(hemisphere, directory)
        print(f'{hemisphere}: {len(df)} L1b files in {directory}', flush=True)
        found.append(df)
    found = pd.concat(found, ignore_index=True)
    dup_names = found['granule'][found['granule'].duplicated()]
    if len(dup_names):
        raise SystemExit(f'{len(dup_names)} file names appear in more than one directory, e.g. {dup_names.iloc[0]}')

    old = pd.read_parquet(out) if os.path.isfile(out) else None
    if old is not None:
        known = dict(zip(old['granule'], old['granule_id']))
        new = found[~found['granule'].isin(known)].sort_values(['start_time', 'granule'])
        next_id = int(old['granule_id'].max()) + 1
        new = new.assign(granule_id=np.arange(next_id, next_id + len(new)))
        kept = found[found['granule'].isin(known)].assign(granule_id=lambda d: d['granule'].map(known))
        missing = old[~old['granule'].isin(found['granule'])].copy()
        table = pd.concat([kept, new, missing.drop(columns=['exclusion_reason'], errors='ignore')],
                          ignore_index=True)
        print(f'{len(kept)} files already in the inventory, {len(new)} new, {len(missing)} no longer found')
    else:
        table = found.sort_values(['start_time', 'granule']).reset_index(drop=True)
        table['granule_id'] = np.arange(len(table))
        missing = table.iloc[:0]
    table = table.sort_values('granule_id').reset_index(drop=True)
    table['granule_id'] = table['granule_id'].astype(np.uint32)
    table['region'] = table['hemisphere'].map(lambda h: archive.REGION_FOR_HEMISPHERE[archive.HEMISPHERE_DIRS[h]])
    table['year'] = table['start_time'].dt.year.astype(np.int16)
    table['year_stop'] = table['stop_time'].dt.year.astype(np.int16)

    reason = pd.Series(None, index=table.index, dtype=object)
    present = ~table['granule'].isin(set(missing['granule']))
    reason[~present] = 'file not found'
    for idx, owner in find_contained(table[present]).items():
        reason[idx] = f'duplicate: inside {owner}'
    table['exclusion_reason'] = reason
    print(f"{int(reason.str.startswith('duplicate').sum())} files excluded as duplicates", flush=True)

    columns = ['granule_id', 'granule', 'hemisphere', 'region', 'path', 'size_bytes', 'product', 'baseline',
               'start_time', 'stop_time', 'year', 'year_stop', 'exclusion_reason']
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    table[columns].to_parquet(out + '.tmp', index=False)
    os.replace(out + '.tmp', out)
    print(f'wrote {len(table)} granules to {out}')


if __name__ == '__main__':
    main()
