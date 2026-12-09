#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jan 11 13:51:09 2024

@author: ben
"""

import pointCollection as pc
import json
import os
import glob
import sys

def make_queue(args, argv, GI_file=None):

    base_cmd = ' '.join([arg for arg in argv if arg not in ['--make_queue']+['-q'] + ['--GI_glob'] + [args.GI_glob]])

    if GI_file is not None:
        base_cmd += f' --GI_file {GI_file}'
    else:
        GI_file=args.GI_file

    if args.tile_dir is None:
        tile_dir = os.path.dirname(GI_file).replace('by_file','tiles')
        base_cmd += f' --tile_dir {tile_dir}'
    else:
        tile_dir=args.tile_dir

    if not os.path.isdir(tile_dir):
        os.makedirs(tile_dir, exist_ok=True)

    xyb = pc.geoIndex().from_file(GI_file).bins_as_array()
    for xb, yb in zip(*xyb):
        print(base_cmd +' '+f' --xy0 {int(xb)} {int(yb)}')

def make_bin_file(args):

    with open(args.fields_file,'r') as fh:
        fields=json.load(fh)

    tile_name=os.path.join(args.tile_dir, f'E{int(args.xy0[0])}_N{int(args.xy0[1])}.h5')

    if os.path.isfile(tile_name):
        os.remove(tile_name)

    D=pc.data().from_list(
        pc.geoIndex().from_file(args.GI_file).query_xy([[int(args.xy0[0])],[int(args.xy0[1])]], fields=fields))

    pc.indexedH5.data(bin_W=[1.e4, 1.e4]).to_file(
        D,
        tile_name)


def __main__():

    from argparse import ArgumentParser

    parser=ArgumentParser('collect CS2 data from individual output files into tiles',
                          fromfile_prefix_chars="@")
    parser.add_argument('--GI_file','-G', type=str)
    parser.add_argument('--GI_glob', type=str)
    parser.add_argument('--make_queue','-q', action='store_true')
    parser.add_argument('--xy0', type=int, nargs=2)
    parser.add_argument('--tile_dir', type=str)
    parser.add_argument('--fields_file', type=str)
    args, _=parser.parse_known_args()

    if args.make_queue:
        if args.GI_glob is None:
            make_queue(args, sys.argv)
        else:
            GI_files=glob.glob(args.GI_glob)
            for GI_file in GI_files:
                make_queue(args, sys.argv, GI_file=GI_file)
        return

    make_bin_file(args)

if __name__=='__main__':
    __main__()
