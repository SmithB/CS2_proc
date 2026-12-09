#! /usr/bin/env python3

# -*- coding: utf-8 -*-
"""
Created on Wed Nov  6 15:08:10 2013
Example of usage: 
./make_file_index_from_CUT_index.py ../listings/CUT_index/L1_BD_list.txt SIR_SIN_L1_BD "../orbit//by_year/*/*.txt"

@author: ben
"""
import re, glob, os, sys, datetime
import numpy as np
from osgeo import ogr, osr
from scipy.interpolate import InterpolatedUnivariateSpline

import time

def range_overlap(r_test, r0):
    #check if tested range spans template range
    if r_test[0]<=r0[0] and r_test[1]>=r0[1]:
        return True
    # check if upper EP is in range
    if r_test[1]>=r0[0] and r_test[1]<=r0[1]:
        return True
    # check if lowe EP is in range
    if r_test[0]>=r0[0] and r_test[0]<=r0[1]:
        return True
    return False

def seg_hits_box(seg_x, seg_y, box_x, box_y):
    seg_x_range=np.array([np.min(seg_x), np.max(seg_x)])
    seg_y_range=np.array([np.min(seg_y), np.max(seg_y)])

    if range_overlap(seg_x_range, box_x) and range_overlap(seg_y_range, box_y):
        return True
    return False

def parse_listings(list_file, baseline):
    time_re=re.compile("(\d{4})(\d{2})(\d{2})T(\d{2})(\d{2})(\d{2})")
    #AllTime_re=re.compile("(\d+T\d+_\d+T\d+).*C00(\d).DBL");
    AllTime_re=re.compile(f"(\d+T\d+_\d+T\d+).*{baseline}00(\d).nc");
    file_re=re.compile("\.\/.*(SIR.*)")
    
    times=list()
    files=list()
    to_days=1./np.array([24., 24.*60., 24.*3600.])
    accept_count=0
    skip_count=0
    ver_for_time=dict();
    file_for_time=dict();
    time_for_time=dict();
    #for file_count, list_file in enumerate(list_of_files):
    if os.path.isfile(list_file):
        print( "OPENING list file:"+list_file)
        ff=open(list_file)
        for count, line in enumerate(ff):
            M0=file_re.search(line)
            M1=time_re.findall(line)
            if M0 is None or M1 is None or len(M1)<2:
                print( "RE failed for %s" % line.rstrip())
                continue         
            M2=AllTime_re.search(line);
            if M2 is None:
                print(line)
                skip_count += 1
                continue
            #print line
            T_key= M2.group(1)
            this_ver=int(M2.group(2));
            #print "M2g is %s, version=%d" % (T_key, this_ver)
            if T_key in ver_for_time and ver_for_time[T_key]>this_ver:
                print( "skipping %s because have version %d" %(line.rstrip(), ver_for_time[T_key]))
                skip_count=skip_count+1
                continue
            T0=datetime.datetime(*map(int, M1[0][0:3])).toordinal()+np.dot(np.array([*map(float, M1[0][3:])]), to_days);
            T1=datetime.datetime(*map(int, M1[1][0:3])).toordinal()+np.dot(np.array([*map(float, M1[1][3:])]), to_days);
            ver_for_time[T_key]=this_ver
            file_for_time[T_key]=M0.group(0)
            time_for_time[T_key]=[T0, T1]
            accept_count=accept_count+1
        ff.close();
    
    
    print("accepted %d files, skipped %d files\n" % (accept_count, skip_count))
    ff=None
    return file_for_time, time_for_time

def parse_groundtracks(gt_str):
    gt_re=re.compile('(\d{4})-(\d{2})-(\d{2})_(\d{2}):(\d{2}):(\d+\.\d+)\t(\d+)\t(\S+)\t(\S+)')
    lat=list()
    lon=list()
    T=list()
    to_secs=1./np.array([24., 24.*60, 24.*3600.])
    count=0;
    ind=0;
    print( f"-----gt_str is {gt_str}")
    if isinstance(gt_str, (list, tuple)):
        gt_files = []
        for gti in gt_str:
            gt_files += glob.glob(gti)
    else:
        gt_files = glob.glob(gt_str)
    print(f"\t\t found {len(gt_files)} groundtrack files")
    
    for gt_name in gt_files:
        print(f"\t parsing {gt_name}")
        gt_file=open(gt_name)
        for line in gt_file:
            if line[0]=='#':
                continue
            #print line
            M=gt_re.findall(line)[0]
            
            if M is None:
                continue
            try:
                thedate=datetime.date(*map(int, M[0:3])).toordinal()
                thetime=np.dot(np.array([*map(float, M[3:6])]), to_secs)
                lonlat = [*map(float, M[7:9])]
            except Exception as e:
                print("problem:\n\t"+line)    
            T.append(thedate+thetime)
            lon.append(lonlat[0])
            lat.append(lonlat[1])
            count += 1
                        
            if np.mod(count, 1000000)==0:
                print( "  GT seg count=%d" % count)
    gt_file=None
    T, ind=np.unique(np.array(T), return_index=True)
    #ind=np.argsort(T)
    #T=T[ind]
    latlon=np.c_[np.array(lon), np.array(lat), np.zeros(len(lon))];
    return np.array(T), latlon[ind,:]

#---------------------------------------------------
#-----------   do the work

from argparse import ArgumentParser

parser=ArgumentParser()
parser.add_argument('list_file', type=str)
parser.add_argument('out_name', type=str)
parser.add_argument('gt_files', nargs='+', type=str)
parser.add_argument('--baseline', type=str, default='E')
args=parser.parse_args()

list_file=sys.argv[1]
out_name=sys.argv[2]
gt_files=sys.argv[3:]

ll_ref=osr.SpatialReference()
ll_ref.ImportFromEPSG(4326)
xyz_ref=osr.SpatialReference()
xyz_ref.ImportFromEPSG(4978)
ll2xyz=osr.CoordinateTransformation(ll_ref, xyz_ref)
xyz2ll=osr.CoordinateTransformation(xyz_ref, ll_ref)

# read the file list
print (" list file is %s" % args.list_file)
file_dict, time_dict=parse_listings(args.list_file, args.baseline)

print( "found %d files" % len(file_dict.keys()))

print( "now reading the GT files")

# read the ground-track file
t_GT, llz_gt=parse_groundtracks(args.gt_files)
print( "done reading the GT files")

# transform the ground tracks
# check what version of proj4 we are using
if np.abs(np.sqrt(np.sum(np.array(ll2xyz.TransformPoint(0, -180, 0))**2 ))-6378137)<5000:
    latlon=True
    xyz_gt=np.array([ll2xyz.TransformPoint(llz_gt[k,1], llz_gt[k,0], llz_gt[k,2]) for k in range(0, llz_gt.shape[0])])
else:
    latlon=False
    xyz_gt=np.array([ll2xyz.TransformPoint(llz_gt[k,0], llz_gt[k,1], llz_gt[k,2]) for k in range(0, llz_gt.shape[0])])

# pull out the list of files that are within the orbit time bounds
key_list=sorted(time_dict.keys())
file_time=np.array([np.array(time_dict[k]) for k in key_list])
good=np.all(np.logical_and(file_time > np.min(t_GT.ravel()),  file_time < np.max(t_GT.ravel())), axis=1)
file_list=[file_dict[k] for k in key_list]

# interpolate the ground tracks to the start and end times
xyz0_file=np.nan+np.zeros([file_time.shape[0], 3])
xyz1_file=xyz0_file.copy()

for ii in range(3):
    t_obj=InterpolatedUnivariateSpline(t_GT.ravel(), xyz_gt[:,ii],k=3)
    xyz0_file[good,ii]=t_obj(file_time[good,0])
    xyz1_file[good,ii]=t_obj(file_time[good,1])


llz0_file=np.array([xyz2ll.TransformPoint(xyz0_file[k,0], xyz0_file[k,1], xyz0_file[k,2]) for k in range(0, xyz0_file.shape[0])])
llz1_file=np.array([xyz2ll.TransformPoint(xyz1_file[k,0], xyz1_file[k,1], xyz1_file[k,2]) for k in range(0, xyz0_file.shape[0])])
if latlon:
    # swap the columns of llz0_file
    llz0_file=llz0_file[:, [1, 0, 2]]
    llz1_file=llz1_file[:, [1, 0, 2]]

# setup the output shape files
driver=ogr.GetDriverByName("ESRI Shapefile")

extensions=( '_south.shp', '_north.shp')
lat_ranges=( [-90, -60],[55, 90], )
lon_ranges=( [-180, 180], [-73, -20])
EPSGs=[3031, 3413]

refsys_list=list()
xform_list=list()
fdef=ogr.FieldDefn('filename', ogr.OFTString)
fdef.SetWidth(80)
lyr_list=list()
ds_list=list()
featureDefn_list=list()

for ii in range(2):
    out_file=args.out_name+extensions[ii]
    print("out_file is : "+out_file)

    if os.path.isfile(out_file):
        os.remove(out_file)
        
    ds_list.append(driver.CreateDataSource(out_file))
    refsys_list.append(osr.SpatialReference())
    refsys_list[ii].ImportFromEPSG(EPSGs[ii])
    xform_list.append(osr.CoordinateTransformation(ll_ref, refsys_list[ii]))
    lyr_list.append(ds_list[ii].CreateLayer("CS2_segs", geom_type=ogr.wkbLineString, srs=refsys_list[ii]))
    lyr_list[ii].CreateField(fdef)
    featureDefn_list.append(lyr_list[ii].GetLayerDefn())

ns_counts=np.zeros(2)
for count, this_file in enumerate(file_list):
    ind=None
    for ii in range(len(lat_ranges)):
        if seg_hits_box((llz0_file[count,0], llz1_file[count,0]), (llz0_file[count,1], llz1_file[count,1]), lon_ranges[ii], lat_ranges[ii]):
            ind=ii
    if ind is None:
        continue
    if np.mod(count, 10000)==0:
        print( "S_count=%d, N_count=%d" % (ns_counts[0], ns_counts[1]))
    ns_counts[ind]=ns_counts[ii]+1
    geom=ogr.Geometry(ogr.wkbLineString)
    if latlon:
        pt0=xform_list[ind].TransformPoint(llz0_file[count,1], llz0_file[count,0])
        pt1=xform_list[ind].TransformPoint(llz1_file[count,1], llz1_file[count,0])
    else:
        pt0=xform_list[ind].TransformPoint(llz0_file[count,0], llz0_file[count,1])
        pt1=xform_list[ind].TransformPoint(llz1_file[count,0], llz1_file[count,1])
    geom.AddPoint(pt0[0], pt0[1] )
    geom.AddPoint(pt1[0], pt1[1] )

    feature=ogr.Feature(featureDefn_list[ind])
    feature.SetGeometry(geom)
    feature.SetField('filename', this_file)
    lyr_list[ind].CreateFeature(feature)
    geom.Destroy()
    feature.Destroy()

for ii in range(2):
    lyr_list[ii]=None
    ds_list[ii]=None
