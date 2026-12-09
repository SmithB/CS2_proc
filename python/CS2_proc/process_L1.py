#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Process one CryoSat-2 SARIn L1b file into POCA and swath elevations.

process_L1_file() is the single-file pipeline shared by scripts/proc_CS2_L1_file.py
(indexedH5 output, one file per L1b file) and scripts/proc_CS2_archive.py
(GeoParquet archive partitions).
"""

import datetime
import numpy as np

__all__ = ["DEFAULT_OPTIONS", "TAI2000_MINUS_DELTA_TIME", "TAI_MINUS_UTC", "delta_time_from_tai2000",
           "year_from_tai2000", "check_options", "assign_record_fields", "process_L1_file"]

from .CS2_L1 import CS2_L1
from .proc_swath import proc_swath_bursts, reduce_swath
from .proc_POCA import pick_bursts
from .locate_CS import locate_returns
from .select_ambiguity import get_DEM, get_geoid, select_ambiguity

# Processing options and their defaults.  The defaults reproduce the python
# processing as of 2026-12; the MATLAB code's choices are noted in each
# option's help (scripts/proc_CS2_L1_file.py).
DEFAULT_OPTIONS = {
    'POCA_C_min': 0.75,
    'POCA_envelope_peaks': 'rms',
    'POCA_envelope_extrapolate': True,
    'swath_C_min': 0.75,
    'swath_max_gap': 0,
    'swath_bridge_phase_jumps': False,
    'swath_damping_weight': 1.e-4,
    'ambiguity_min_count': 3,
}

# time_20_ku is TAI seconds since 2000-01-01T00:00:00 (TAI).  GPS = TAI - 19 s, and
# 2000-01-01T00:00:00 GPS is GPS second 630720000, so the TAI epoch is GPS second
# 630719981.  delta_time (as in ICESat-2) is GPS seconds since 2018-01-01T00:00:00 UTC
# = GPS second 1198800018.
TAI2000_MINUS_DELTA_TIME = 1198800018. - 630719981.


def delta_time_from_tai2000(t):
    '''
    ICESat-2 delta_time (GPS seconds since 2018-01-01T00:00:00 UTC) from CryoSat-2
    time_20_ku (TAI seconds since 2000-01-01T00:00:00).
    '''
    return np.asarray(t, dtype=float) - TAI2000_MINUS_DELTA_TIME


# TAI - UTC (s) from each UTC date on (CS2 data begin in 2010)
TAI_MINUS_UTC = (((1999, 1, 1), 32), ((2006, 1, 1), 33), ((2009, 1, 1), 34), ((2012, 7, 1), 35),
                 ((2015, 7, 1), 36), ((2017, 1, 1), 37))


def year_from_tai2000(t):
    '''
    decimal year from CryoSat-2 time_20_ku (TAI seconds since 2000-01-01T00:00:00 TAI):
    2000 + UTC calendar seconds since 2000-01-01 (leap seconds not counted) / (365.25 days).
    This is the convention of altimetryFit (read_ICESat2, read_CS2_data, and the tide
    calculation in apply_tides); after 2016 it is delta_time/(365.25 days) + 2018 + 0.5/365.25.
    '''
    t = np.asarray(t, dtype=float)
    # TAI seconds since 2000 at the start of each TAI_MINUS_UTC entry
    starts = np.array([(datetime.datetime(*date) - datetime.datetime(2000, 1, 1)).total_seconds() + dt
                       for date, dt in TAI_MINUS_UTC])
    dt = np.array([dt for _, dt in TAI_MINUS_UTC], dtype=float)
    ii = np.maximum(np.searchsorted(starts, t, side='right') - 1, 0)
    return 2000. + (t - dt[ii])/(24*3600*365.25)


def check_options(options):
    '''DEFAULT_OPTIONS updated with options; unknown names raise a ValueError'''
    unknown = set(options) - set(DEFAULT_OPTIONS)
    if unknown:
        raise ValueError(f'unknown processing options: {sorted(unknown)}')
    return {**DEFAULT_OPTIONS, **options}


def assign_record_fields(D, D_L1):
    '''
    Copy per-record (burst) values from the L1b 20-Hz data to each point of D:
        time: decimal year, UTC-based (year_from_tai2000).  Output before 2026-12-08
              had 2000 + time_20_ku/(365.25 days), TAI-based: TAI - UTC (37 s since
              2017) later.
        delta_time: GPS seconds since 2018-01-01T00:00:00 UTC
        abs_orbit, ascending: see CS2_L1.assign_orbit
    '''
    D_20Hz = D_L1.data['20Hz']
    burst = np.asarray(D.burst).astype(int)
    t = np.asarray(D_20Hz.time_20_ku, dtype=float)[burst]
    D.assign(time=year_from_tai2000(t),
             delta_time=delta_time_from_tai2000(t),
             abs_orbit=np.asarray(D_20Hz.abs_orbit)[burst],
             ascending=np.asarray(D_20Hz.ascending)[burst])
    return D


def process_L1_file(L1_file, hemisphere, DEM_files, geoid_file=None, **options):
    '''
    POCA and swath elevations from one SARIn L1b file.

    Parameters
    ----------
    L1_file : str
        L1b netCDF file.
    hemisphere : int
        1 (north, x and y in EPSG:3413) or -1 (south, EPSG:3031).
    DEM_files : str or list of str
        reference DEM(s) used to select the phase ambiguity, in priority order
        (see select_ambiguity.get_DEM).
    geoid_file : str, optional
        geoid grid used where no DEM has data (see select_ambiguity.get_geoid).
    **options : see DEFAULT_OPTIONS.

    Returns
    -------
    dict with
        POCA, swath : pointCollection.data or None
            POCA points and reduced (~200 m block) swath points.  Heights are
            WGS84 ellipsoid heights in the orbit's frame (see archive.SOURCE_FRAME).
        attrs : dict
            the L1b global attributes kept by CS2_L1.read_global_attrs
        n_bursts, n_bursts_ok : int
            records in the file, and records that could be processed
        options : dict
            the options used
        messages : list of str
    '''
    opts = check_options(options)
    if isinstance(DEM_files, str):
        DEM_files = [DEM_files]
    messages = []

    D_L1 = CS2_L1(hemisphere=hemisphere).from_nc(L1_file)
    D_L1.get_SC_coords()
    out = {'POCA': None, 'swath': None, 'attrs': D_L1.attrs, 'options': opts,
           'n_bursts': int(D_L1.N_bursts), 'n_bursts_ok': int(np.sum(D_L1.burst_ok)),
           'messages': messages}

    # candidate returns (a file with no candidates of one kind gives an empty data object)
    D_sw = proc_swath_bursts(D_L1, Cmin=opts['swath_C_min'], max_gap=opts['swath_max_gap'],
                             bridge_phase_jumps=opts['swath_bridge_phase_jumps'])
    D_POCA = pick_bursts(D_L1, C_min=opts['POCA_C_min'], envelope_peaks=opts['POCA_envelope_peaks'],
                         envelope_extrapolate=opts['POCA_envelope_extrapolate'])
    D_ret = {'swath': D_sw if D_sw.size > 0 else None, 'POCA': D_POCA if D_POCA.size > 0 else None}
    D_ambig = {key: locate_returns(D_L1, D) for key, D in D_ret.items() if D is not None}
    if not D_ambig:
        messages.append('no POCA or swath candidates')
        return out

    # reference heights for the three ambiguities of each return
    get_DEM(list(D_ambig.values()), DEM_files)
    if geoid_file is not None:
        get_geoid(list(D_ambig.values()), geoid_file)

    for key, DA in D_ambig.items():
        D_sel = select_ambiguity(D_ret[key], DA, min_count=opts['ambiguity_min_count'])
        if D_sel is None:
            messages.append(f'no {key} points with a selected ambiguity')
            continue
        if key == 'swath':
            # reduce the swath data to one point every ~200 m
            D_sel = reduce_swath(D_sel, D_L1.dYdPhi, damping_weight=opts['swath_damping_weight'])
            if D_sel is None:
                messages.append('no swath blocks')
                continue
            # reduce_swath averages the two samples nearest each block median; values that
            # are constant within a segment come back as floats
            D_sel.assign(burst=np.round(D_sel.burst).astype(int),
                         ret_count=np.round(D_sel.ret_count).astype(int),
                         ambiguity=np.round(D_sel.ambiguity).astype(np.int8))
        out[key] = assign_record_fields(D_sel, D_L1)
    return out
