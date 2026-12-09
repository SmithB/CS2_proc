#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Dec 27 13:00:43 2023

@author: ben
"""

import pointCollection as pc
import CS2_proc as CS2p
import sys
import re
import os
import glob
import json
import h5py

def make_filenames(args, L1_file):

    # Outputs will be stored by year
    CS2_re=re.compile(r'SIN_1B_(\d{4})(\d\d)(\d\d)T')
    year=CS2_re.search(L1_file).group(1)

    # make output directories
    dirs={}
    for name, subs in zip( ['top','year','POCA','swath'],
                          [[''],  [year], [year, 'POCA'], [year,'swath']]):
        temp=[args.retrack_base]+subs
        dirs[name]=os.path.join(*temp)

    # exist_ok: parallel jobs may create the same year directory at the same time
    for thedir in dirs.values():
        os.makedirs(thedir, exist_ok=True)

    # define output files
    out_files={'swath':os.path.join(dirs['swath'], os.path.basename(L1_file).replace('.nc','_swath.h5')),
                'POCA':os.path.join(dirs['POCA'],  os.path.basename(L1_file).replace('.nc','_POCA.h5'))}
    return out_files

def options_from_args(args):
    '''processing options (see CS2_proc.process_L1.DEFAULT_OPTIONS) from the command-line arguments'''
    return {'POCA_envelope_peaks': args.POCA_envelope_peaks,
            'POCA_envelope_extrapolate': not args.POCA_no_envelope_extrapolation,
            'swath_max_gap': args.swath_max_gap,
            'swath_bridge_phase_jumps': args.swath_bridge_phase_jumps}

def add_processing_args(parser):
    '''command-line arguments for the processing options, shared with proc_CS2_archive.py'''
    parser.add_argument('--POCA_envelope_peaks', type=str, default='rms', choices=['rms', 'mean'],
                        help='power peaks that define the POCA power envelope must exceed half of the rms (python) or the mean (MATLAB) of the smoothed power')
    parser.add_argument('--POCA_no_envelope_extrapolation', action='store_true',
                        help='reject POCA candidates after the last power-envelope peak (MATLAB behavior)')
    parser.add_argument('--swath_max_gap', type=int, default=0,
                        help='merge swath segments separated by up to this many samples (MATLAB: 4)')
    parser.add_argument('--swath_bridge_phase_jumps', action='store_true',
                        help='with --swath_max_gap, also merge across phase jumps (MATLAB behavior), not only across low-coherence gaps')
    return parser

def make_queue(args, argv):

    base_cmd = ' '.join([arg for arg in argv if arg not in ['--queue_glob']+['-q'] +args.queue_glob ])

    for queue_str in args.queue_glob:
        for L1_file in glob.glob(queue_str):
            if not args.Replace:
                # check if output files exist
                out_files = make_filenames(args, L1_file)
                if os.path.isfile(out_files['POCA']) and os.path.isfile(out_files['swath']):
                    continue
            print(f"{base_cmd} --L1_file {L1_file} ")

def __main__():

    from argparse import ArgumentParser

    parser=ArgumentParser('reduce CS2 L1 file to POCA and swath-based elevation estimates',
                          fromfile_prefix_chars="@")
    parser.add_argument('--hemisphere','-H', type=int, default=-1)
    parser.add_argument('--DEM_file','-D', type=str, required=True)
    parser.add_argument('--fallback_DEM_file', type=str, action='append',
                        help='DEM used where DEM_file has no data (may be repeated, in priority order).  '
                             'Should cover all land around the ice, e.g. a filled ArcticDEM mosaic.')
    parser.add_argument('--geoid_file','-G', type=str,
                        help='geoid grid in the DEM projection, used as the reference height where no DEM has data.  '
                             'Use only if the DEMs cover all land, so that the geoid is used only over water.')
    add_processing_args(parser)
    parser.add_argument('--L1_file', type=str)
    parser.add_argument('--queue_glob','-q', type=str, nargs='+')
    parser.add_argument('--retrack_base','-b', type=str, default='.')
    parser.add_argument('--Replace', action='store_true')
    args, _=parser.parse_known_args()

    if args.queue_glob is not None:
        make_queue(args, sys.argv)
        return


    out_files = make_filenames(args, args.L1_file)
    for out_file in out_files.values():
        if os.path.isfile(out_file):
            os.remove(out_file)

    DEM_files = [args.DEM_file] + (args.fallback_DEM_file or [])
    options = options_from_args(args)
    result = CS2p.process_L1_file(args.L1_file, args.hemisphere, DEM_files,
                                  geoid_file=args.geoid_file, **options)
    for message in result['messages']:
        print(f"{args.L1_file}: {message}")

    meta = {'L1b_file': os.path.basename(args.L1_file),
            'DEM_files': json.dumps(DEM_files),
            'geoid_file': args.geoid_file or '',
            'processing_options': json.dumps(result['options']),
            'CS2_proc_commit': CS2p.provenance.commit_string() or '',
            **{'L1b_'+key: val for key, val in result['attrs'].items()}}
    for kind in ['POCA', 'swath']:
        D = result[kind]
        if D is None:
            print(f"No {kind} points found for {args.L1_file}")
            continue
        # write the data to an indexed h5 (100-km bins)
        pc.indexedH5.data(bin_W=[1.e5, 1.e5]).to_file(D, out_files[kind])
        with h5py.File(out_files[kind], 'r+') as h5f:
            for key, val in meta.items():
                h5f.attrs[key] = val

if __name__=='__main__':
    __main__()
