#! /usr/bin/env python

#Baseline D:
#clip_and_get.py SIR_SIN_L1_BC_north.shp  ../clip_files/Greenland_outline_PS.shp /Volumes/ice2/ben/CS2_data/L1_D/north/
#clip_and_get.py SIR_SIN_L1_BD_south.shp ../clip_files/W_Ant_ps.shp /Volumes/ice2/ben/CS2_data/L1_D/South/
#clip_and_get.py SIR_SIN_L1_BD_south.shp ../clip_files/E_Ant.shp /Volumes/ice2/ben/CS2_data/L1_D/South/

#Baseline C:
# clip_and_get.py  SIR_SIN_L1_BC_north.shp  ../clip_files/Greenland_outline_PS.shp /Volumes/insar6/ben/Cryosat/L1_C/north/

# baseline E:
# make_CS2_download_cmds.py /Volumes/ice1/ben/Cryosat/index_files/CS2_index_Jan_3_2024_south.shp /Volumes/ice1/ben/Cryosat/clip_files/W_Ant_ps.shp

import os, re, glob
from subprocess import call

import argparse

parser=argparse.ArgumentParser('make download commands based on a groundtrack file and a clipping file', fromfile_prefix_chars='@')
parser.add_argument('--seg_file', type=str, help='file containing segment locations, must be readable by ogr')
parser.add_argument('--clip_file', type=str, help='file containing polygon that should be intersected by the CS2 tracks, in polar stereographic projection (EPSG:3031 or EPSG:3413)')
parser.add_argument('--data_glob', type=str, help='Quoted search string pointing at directories containing existing Cryosat-2 files.')
parser.add_argument('--credential_file', type=str, help='file containing username and password for ESA account, comma separated, no space')
parser.add_argument('--script_file', type=str, help='output script file')
args,_=parser.parse_known_args()

seg_shape_base=os.path.basename(args.seg_file)
clip_base=os.path.basename(args.clip_file)
(clip_base, ext)=os.path.splitext(clip_base)

out_dir=seg_shape_base+"-"+clip_base
print( "out_dir  = " + out_dir)
if not os.path.isdir(out_dir):
    os.mkdir(out_dir)
ogr_cmd = ["ogr2ogr","-overwrite","-f", "gmt","-clipsrc", args.clip_file, out_dir+"/segs.gmt", args.seg_file]
print(' '.join(ogr_cmd))
call(ogr_cmd)

print( "Done with gdal")


with open(args.credential_file,'r') as fh:
    for line in fh:
        CS2_credentials=line.rstrip()

if args.script_file is None:
    args.script_file=out_dir+"/lftp_script"

gmt_re=re.compile("@D(.*CS_...._SIR.*)")

# make a dictionary of input files:
file_dict=dict()
for this_file in glob.glob(args.data_glob+'/*.nc'):
    file_dict[os.path.basename(this_file)]=this_file
for this_file in glob.glob(args.data_glob+'/*/*.nc'):
    file_dict[os.path.basename(this_file)]=this_file

print("local: have %d files" % len(file_dict))

with open(args.script_file,'w') as lscr:

    lscr.write(f"open science-pds.cryosat.esa.int -u {CS2_credentials}\nset cmd:queue-parallel 8\n")
    redundant_count=0
    new_count=0
    gmt_file=open(out_dir+"/segs.gmt")
    for line in gmt_file:
        M=gmt_re.search(line)
        if M is None:
            continue
        file_to_get=M.group(1)
        cs_file_name=os.path.basename(file_to_get)
        #G=glob.glob(data_base+'/*/'+ cs_file_name)
        #G1=glob.glob(data_base+'/'+ cs_file_name)
        #if len(G) == 0 and len(G1)==0:
        if cs_file_name not in file_dict:
            new_count += 1
            lscr.write("queue get "+file_to_get+"\n");
        else:
            redundant_count += 1

print('%d redundant files, %d new files' % (redundant_count, new_count))
