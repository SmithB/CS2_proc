#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jan  3 11:33:39 2024

@author: ben
"""
import numpy as np
import pointCollection as pc

def get_DEM(DAs, DEM_files):
    '''
    Interpolate DEM heights at the ambiguity locations in each of DAs (assigned to the DEM field).

    DEM_files is a filename or a list of filenames in priority order: each
    file after the first fills locations where the earlier files have no data.
    The first DEM should be the best one for the ice; later ones can fill
    in the surrounding land, so that every candidate location over land has a
    reference height (see select_ambiguity).
    '''
    if isinstance(DEM_files, str):
        DEM_files = [DEM_files]
    res=1.e4
    pad=5.e2
    ixys = []
    all_xy=set()
    for DA in DAs:
        _, ixy = pc.unique_by_rows( np.round(np.c_[DA.x[:,1], DA.y[:,1]]/res)*res, return_dict=True)
        ixys += [ixy]
        DA.assign(DEM=np.zeros_like(DA.x)+np.nan)
        all_xy.update(ixy)

    for xy0 in all_xy:
        xy_temps = []
        to_search=[]
        for count, ixy in enumerate(ixys):
            if xy0 in ixy:
                xy_temps += [DAs[count].copy_subset(ixy[xy0], by_row=True, datasets=['x','y'])]
                to_search += [count]
        xy_temp = pc.data().from_list(xy_temps)

        for DEM_file in DEM_files:
            if not any(np.any(~np.isfinite(DAs[ind].DEM[ixys[ind][xy0],:])) for ind in to_search):
                break
            DEM=pc.grid.data().from_geotif(DEM_file, bounds=xy_temp.bounds(pad=pad))
            if not hasattr(DEM,'z'):
                continue
            for ind, xy_temp_i in zip(to_search, xy_temps):
                ii=ixys[ind][xy0]
                z = DAs[ind].DEM[ii,:]
                missing = ~np.isfinite(z)
                z[missing] = DEM.interp(xy_temp_i.x, xy_temp_i.y)[missing]
                DAs[ind].DEM[ii,:] = z

def get_geoid(DAs, geoid_file, pad=1.e4):
    '''
    Interpolate a geoid grid (in the same projection as the DEM) at the ambiguity locations.

    select_ambiguity compares candidate locations that are off the DEM with the geoid.
    '''
    xy = pc.data().from_list([pc.data().from_dict({'x':DA.x.ravel(), 'y':DA.y.ravel()}) for DA in DAs])
    good = np.isfinite(xy.x) & np.isfinite(xy.y)
    for DA in DAs:
        DA.assign(geoid=np.zeros_like(DA.x)+np.nan)
    if not np.any(good):
        return
    geoid = pc.grid.data().from_geotif(geoid_file, bounds=xy[good].bounds(pad=pad))
    if not hasattr(geoid, 'z'):
        return
    for DA in DAs:
        DA.geoid[:] = geoid.interp(DA.x.ravel(), DA.y.ravel()).reshape(DA.x.shape)

def select_ambiguity(D0, DA, min_count=3):
    '''
    Select the phase ambiguity that best matches the DEM for each return.

    Returns are grouped by burst and ret_count (a swath segment shares one
    unwrapped phase, so one ambiguity applies to all of its samples).  The
    ambiguity is chosen using the samples for which every ambiguity has a
    reference height: the DEM, or, if DA has a geoid field (from get_geoid),
    the geoid where the DEM has no data (as in select_swath_ambiguity_BD.m).
    For each ambiguity, the mean absolute residual (R) and the mean absolute
    deviation of the residuals from their median (spread) are calculated.  If
    the best R and the best spread disagree (and the group has more than
    min_count usable samples), the group is dropped unless one is clearly
    better.  Groups with no usable samples are dropped.

    All samples in the group whose height is finite for the selected
    ambiguity are returned, with the DA fields (other than geoid) for that
    ambiguity, and:
        ambiguity: the selected ambiguity (-1, 0, or 1: the phase shift in
            units of 2 pi)
        ambiguity_margin: R of the closest competing ambiguity minus R of
            the selected one (m).  Negative where the spread test selected an
            ambiguity whose R is not the smallest.
    '''
    _, iBR = pc.unique_by_rows(np.c_[D0.burst, D0.ret_count], return_dict=True)
    r=DA.h-DA.DEM
    if 'geoid' in DA.fields:
        off_DEM = ~np.isfinite(DA.DEM)
        r[off_DEM] = DA.h[off_DEM]-DA.geoid[off_DEM]
    rows=[]
    cols=[]
    margins=[]
    for BR, ind in iBR.items():
        usable = np.all(np.isfinite(r[ind,:]), axis=1)
        if not np.any(usable):
            continue
        ri = r[ind[usable],:]
        R = np.mean(np.abs(ri), axis=0)
        med_r = np.median(ri, axis=0)
        spread_r = np.mean(np.abs(ri-med_r), axis=0)

        best_R=np.argmin(R)
        best_spread=np.argmin(spread_r)
        if best_R==best_spread or ri.shape[0] <= min_count:
            # spread and R agree, or there are too few points to judge the spread
            best = best_R
        else:
            frac_R = (R-R.min())/np.maximum(2, R.min())
            frac_spread = (spread_r-spread_r.min())/np.maximum(1, spread_r.min())

            if frac_spread[best_R] < 0.5:
                # We know that the best spread is worse than the spread for best R.  If the
                # increment by which the spread for the best R is less than 50%, use the best_R
                best = best_R
            elif frac_R[best_spread] < 0.1 :
                # If the fractional disadvantage in R for the best spread value is less than 10%
                # select the value associated with the best spread
                best = best_spread
            else:
                # Both the spread and the R are significantly worse when the other determines the
                # optimal ambiguity.  Don't use this segment.
                continue
        ind = ind[np.isfinite(DA.h[ind, best])]
        rows += [ind]
        cols += [np.zeros_like(ind)+best]
        margins += [np.zeros(len(ind))+np.min(np.delete(R, best))-R[best]]

    if len(rows)==0:
        return

    rows=np.concatenate(rows)
    cols=np.concatenate(cols)
    margins=np.concatenate(margins)

    D_out=D0[rows].assign({field:getattr(DA, field)[rows, cols] for field in DA.fields if field != 'geoid'})
    # add the phase shift associated with the best-fitting ambiguity to the phase
    delta_ph_ambig = 2*np.pi*np.array([-1, 0, 1])
    D_out.phase += delta_ph_ambig[cols]
    D_out.assign(ambiguity=(cols-1).astype(np.int8), ambiguity_margin=margins)

    return D_out
