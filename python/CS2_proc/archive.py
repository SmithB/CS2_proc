#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CryoSat-2 POCA and swath archives in the altimetryData GeoParquet format.

The archives use altimetryData's layout, writer, and readers
(altimetryData.database, altimetryData.read.read_box):

    {root}/granules.parquet                                   L1b files: inventory + processing results
    {root}/CS2_POCA/native/data/CS2_POCA_native_{region}_{year}.parquet
    {root}/CS2_swath/reduced/data/CS2_swath_reduced_{region}_{year}.parquet
    (plus stats/, index/, granule_index.parquet, and manifest.json for each)

with region Arctic (EPSG:3413, L1b files from the North directory) or AA (EPSG:3031, South).
Each L1b file is a granule; its granule_id is fixed when it is first added to the inventory
(scripts/make_CS2_granule_table.py).  Each granule is processed on its own
(scripts/proc_CS2_archive.py) into partitions under a work root,

    {work}/partitions/{sensor}/{resolution}/{region}/{year}/S{level-5 cell:016X}/{granule_id:08d}.parquet
    {work}/status/CS2/{granule_id:08d}.json   (or .failed.json)
    {work}/config.json                         DEMs and processing options, fixed for the archive

and the partitions of each region and year are then assembled into the data files
(scripts/build_CS2_archive.py).

The CS2 sensors are not part of altimetryData's built-in tables: register() adds their
schemas, column descriptions, and partition level to altimetryData's module tables.  It is
called by every function here that needs them.
"""

import json
import os

import numpy as np

__all__ = []

SENSORS = {
    # sensor: (resolution, key in process_L1_file's output)
    'CS2_POCA': ('native', 'POCA'),
    'CS2_swath': ('reduced', 'swath'),
}
REGION_FOR_HEMISPHERE = {1: 'Arctic', -1: 'AA'}
HEMISPHERE_DIRS = {'North': 1, 'South': -1}
EPSG_FOR_HEMISPHERE = {1: 3413, -1: 3031}

# A CS2 L1b file is ~100 s (~700 km) of track.  S2 level-5 cells are ~300 km across: each file
# writes ~3 (north) to ~4 (south) partition files per sensor, and the largest cell-year of
# Antarctic swath data stays at a few GB when the data file is built.
PARTITION_LEVEL = 5

DEFAULT_ROOT = '/Volumes/ice1/ben/CS2_data/baseline_E/parquet'
DEFAULT_L1B_DIRS = {'North': '/Volumes/ice3/ben/CS2_data/L1_E/North',
                    'South': '/Volumes/ice3/ben/CS2_data/L1_E/South'}

# Reference frame of the L1b positions.  Baseline-E L1b files are located with DORIS precise
# orbits (vector_source doris_precise; xref_orbit names CS_OPER_AUX_ORBDOR_..._F00N files, the
# POE-F orbit standards, which are realized in ITRF2014).  The files do not state the frame.
SOURCE_FRAME = 'ITRF2014'
SOURCE_FRAME_NOTE = ('ITRF2014, assumed from the orbit solution: the L1b files are located with DORIS precise '
                     'orbits (AUX_ORBDOR F00N, POE-F standards); heights are relative to the WGS84 ellipsoid')

# ---------------------------------------------------------------------------------------------------------------
# schemas
# ---------------------------------------------------------------------------------------------------------------


def _columns():
    import pyarrow as pa
    record = [
        ('abs_orbit', pa.int32()),
        ('ascending', pa.int8()),
        ('ambiguity', pa.int8()),
        ('ambiguity_margin', pa.float32()),
        ('DEM', pa.float32()),
        ('power', pa.float32()),
        ('coherence', pa.float32()),
        ('phase', pa.float32()),
        ('samp', pa.float32()),
        ('range_surf', pa.float64()),
        ('ret_count', pa.int16()),
    ]
    return {
        'POCA': record + [
            ('dPdt_est', pa.float32()),
            ('P_raw', pa.float32()),
        ],
        'swath': record + [
            ('coherence_raw', pa.float32()),
            ('phase_raw', pa.float32()),
            ('block_h_spread', pa.float32()),
            ('block_count', pa.int16()),
        ],
    }


# Descriptions of the CS2 columns, and of the common columns whose altimetryData descriptions
# do not fit CS2 data.
_COMMON_DESCRIPTIONS = {
    'h': ('height above the WGS84 ellipsoid in ITRF2020 at the epoch of the measurement (converted from the '
          'L1b frame, ITRF2014; see dh_frame)', 'm'),
    'dh_frame': ('h minus the height in the L1b frame (ITRF2014, WGS84 ellipsoid): the frame correction that was '
                 'applied', 'm'),
    'granule_id': ('L1b file the point came from: the granule_id key of granules.parquet', ''),
    'source_index': ('0-based 20-Hz record (burst) of the point in its L1b file', ''),
}
_RECORD_DESCRIPTIONS = {
    'abs_orbit': ('absolute orbit number (from the L1b abs_orbit_start/stop attributes; orbits start at the '
                  'ascending node)', ''),
    'ascending': ('1 if the satellite was moving north (latitude increasing) at the record, 0 if south', ''),
    'ambiguity': ('phase ambiguity selected by comparison with the reference DEM: the multiple of 2 pi added to '
                  'the measured phase (-1, 0, or 1)', ''),
    'ambiguity_margin': ('mean absolute DEM residual of the closest competing ambiguity minus that of the selected '
                         'one, over the return (swath segment or POCA point); negative where the spread test '
                         'chose an ambiguity whose residual is not the smallest', 'm'),
    'DEM': ('reference DEM height at the point (WGS84 ellipsoid), used to select the ambiguity', 'm'),
    'power': ('smoothed waveform power at the point (L1b power scaled by echo_scale_factor and '
              '2**echo_scale_pwr)', 'W'),
    'coherence': ('smoothed coherence at the point', ''),
    'phase': ('unwrapped smoothed interferometric phase, including the selected ambiguity', 'radians'),
    'samp': ('waveform sample (range bin) of the point, fractional', 'samples'),
    'range_surf': ('range from the satellite to the point, with the geophysical corrections applied', 'm'),
}
_SENSOR_DESCRIPTIONS = {
    'CS2_POCA': {
        **_COMMON_DESCRIPTIONS, **_RECORD_DESCRIPTIONS,
        'ret_count': ('index of the power-envelope peak used for the POCA point', ''),
        'dPdt_est': ('smoothed rate of change of power with sample at the POCA point', 'W/sample'),
        'P_raw': ('unsmoothed waveform power at the POCA point', 'W'),
    },
    'CS2_swath': {
        **_COMMON_DESCRIPTIONS, **_RECORD_DESCRIPTIONS,
        'power': ('power at the block median: each swath point is the mean of the one or two samples at the median '
                  'residual of its 400-m block (blocks overlap by half)', 'W'),
        'ret_count': ('swath segment (run of coherent, continuous phase) number within the burst', ''),
        'coherence_raw': ('unsmoothed coherence at the block median', ''),
        'phase_raw': ('unsmoothed phase at the block median, unwrapped like phase', 'radians'),
        'block_h_spread': ('16th-to-84th percentile range (about two standard deviations) of the residuals to the '
                           'along-swath spline in the 400-m block', 'm'),
        'block_count': ('number of swath samples in the 400-m block', ''),
    },
}
# where the delta_time of the CS2 sensors comes from (added to altimetryData.timeref.SOURCE_TIME)
_SOURCE_TIME = ("time_20_ku of the point's 20-Hz L1b record (TAI seconds since 2000-01-01T00:00:00 TAI) minus "
                "568080037 s (GPS = TAI - 19 s, and 2018-01-01T00:00:00 UTC is GPS second 1198800018); every "
                "point of a record has the record's time")
# per-cell statistics (altimetryData.database.build_stats) are not useful for these columns
_NO_CELL_STATS = {'abs_orbit', 'ascending', 'ambiguity', 'phase', 'phase_raw', 'samp', 'range_surf', 'ret_count'}

_REGISTERED = False


def register():
    '''
    add the CS2 sensors to altimetryData's schema, description, partition, and time-source tables
    (idempotent)
    '''
    global _REGISTERED
    if _REGISTERED:
        return
    from altimetryData import schema as sc, database as db, timeref
    columns = _columns()
    for sensor, (resolution, kind) in SENSORS.items():
        sc.SCHEMAS[(sensor, resolution)] = sc.COMMON + columns[kind]
        sc.RESOLUTIONS[sensor] = [resolution]
        sc.SENSOR_DESCRIPTIONS[sensor] = _SENSOR_DESCRIPTIONS[sensor]
        db.PARTITION_LEVELS[sensor] = PARTITION_LEVEL
        timeref.SOURCE_TIME[sensor] = _SOURCE_TIME
    sc.NO_CELL_STATS.update(_NO_CELL_STATS)
    _REGISTERED = True


# ---------------------------------------------------------------------------------------------------------------
# paths and configuration
# ---------------------------------------------------------------------------------------------------------------

def default_work_root(root):
    return os.path.join(os.path.dirname(os.path.abspath(root)), os.path.basename(os.path.abspath(root)) + '_work')


def inventory_path(work_root):
    return os.path.join(work_root, 'inventory.parquet')


def status_file(work_root, granule_id):
    return os.path.join(work_root, 'status', 'CS2', f'{int(granule_id):08d}.json')


def failed_file(work_root, granule_id):
    return status_file(work_root, granule_id).replace('.json', '.failed.json')


def config_path(work_root):
    return os.path.join(work_root, 'config.json')


def normalize_config(config):
    '''
    archive configuration with defaults filled in:
        {"options": {processing options (process_L1.DEFAULT_OPTIONS)},
         "North": {"DEM_files": [...], "geoid_file": str or None},
         "South": {...}}
    '''
    from .process_L1 import check_options
    out = {'options': check_options(config.get('options', {}))}
    for hemi in HEMISPHERE_DIRS:
        if hemi not in config:
            continue
        h = config[hemi]
        DEM_files = h['DEM_files']
        out[hemi] = {'DEM_files': [DEM_files] if isinstance(DEM_files, str) else list(DEM_files),
                     'geoid_file': h.get('geoid_file')}
    return out


def fix_config(work_root, config):
    '''
    the archive's configuration: config is written to {work_root}/config.json on the first run;
    later runs must give the same configuration (an archive's granules are all processed alike)
    '''
    config = normalize_config(config)
    path = config_path(work_root)
    if os.path.isfile(path):
        with open(path) as fh:
            stored = normalize_config(json.load(fh))
        if stored != config:
            raise SystemExit(f'the configuration differs from the one this archive was started with ({path}):\n'
                             f'  stored: {json.dumps(stored)}\n  given:  {json.dumps(config)}\n'
                             f'Use a new root/work_root for a different configuration.')
        return stored
    os.makedirs(work_root, exist_ok=True)
    with open(path + '.tmp', 'w') as fh:
        json.dump(config, fh, indent=2)
    os.replace(path + '.tmp', path)
    return config


# ---------------------------------------------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------------------------------------------

def make_tables(result, granule_id, hemisphere):
    '''
    arrow tables in the archive schema from the output of process_L1_file

    Heights and positions are moved from the L1b frame (SOURCE_FRAME) to ITRF2020 at the epoch of
    each point (dh_frame records the change).  Points outside the region's latitude limits
    (altimetryData.collections.REGIONS) are dropped.

    Returns {sensor: table} and {sensor: number of points dropped}
    '''
    import pyproj
    from altimetryData import database as db, itrf, timeref
    from altimetryData.collections import REGIONS
    register()
    region = REGION_FOR_HEMISPHERE[hemisphere]
    to_ll = pyproj.Transformer.from_crs(EPSG_FOR_HEMISPHERE[hemisphere], 4326, always_xy=True)
    tables, dropped = {}, {}
    for sensor, (resolution, kind) in SENSORS.items():
        D = result.get(kind)
        if D is None or D.size == 0:
            continue
        lon, lat = to_ll.transform(np.asarray(D.x, dtype=float), np.asarray(D.y, dtype=float))
        r = REGIONS[region]
        keep = np.isfinite(D.h) & np.isfinite(lat) & (lat >= r['lat_min']) & (lat <= r['lat_max'])
        dropped[sensor] = int(np.sum(~keep))
        if not np.any(keep):
            continue
        cols = {field: np.asarray(getattr(D, field))[keep] for field in D.fields
                if field not in ('x', 'y', 'h', 'time', 'burst')}
        year = timeref.year_from_delta_time(cols['delta_time'])
        h0 = np.asarray(D.h, dtype=float)[keep]
        cols['longitude'], cols['latitude'], cols['h'] = itrf.to_itrf2020(lon[keep], lat[keep], h0, year,
                                                                          SOURCE_FRAME)
        cols['dh_frame'] = cols['h'] - h0
        cols['source_index'] = np.asarray(D.burst)[keep].astype(np.uint32)
        cols['granule_id'] = np.full(cols['h'].size, int(granule_id), dtype=np.uint32)
        tables[sensor] = db.make_table(cols, sensor, resolution, region)
    return tables, dropped


def write_tables(tables, work_root, granule_id, hemisphere):
    '''write each sensor's table into partitions; returns the files written'''
    from altimetryData import database as db
    register()
    files = []
    for sensor, table in tables.items():
        files += db.write_partitions(table, work_root, sensor, SENSORS[sensor][0],
                                     REGION_FOR_HEMISPHERE[hemisphere], granule_id)
    return files
