#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Dec 31 12:29:32 2023

@author: ben
"""

import numpy as np
import pointCollection as pc
from .utils import med_ind_and_spread_for_segment
from .hermite_poly_fit import hermite_design_matrix


def proc_swath_bursts(D_L1, bursts=None, Cmin=0.75, max_gap=0, bridge_phase_jumps=False):
    '''
    Find swath returns (segments of coherent, continuous phase) in a set of bursts.

    max_gap, bridge_phase_jumps: see label_segments.  The defaults give the
    original python behavior; max_gap=4, bridge_phase_jumps=True groups segments
    the way the MATLAB code (proc_CS2_swath_BD.m) did.
    '''
    if bursts is None:
        bursts=np.arange(D_L1.data['WF'].shape[0], dtype=int)
    if D_L1.burst_ok is not None:
        # skip degraded blocks and bursts without a location
        bursts=[burst for burst in bursts if D_L1.burst_ok[burst]]

    dYdPhi=D_L1.h_orbit*D_L1.lambda_c/2/np.pi/D_L1.baseline
    phase_gap_size=200/dYdPhi

    D_sw=[]
    for burst in bursts:
        P = D_L1.P[burst,:]
        Ph = D_L1.Ph[burst,:]
        C = D_L1.C[burst,:].copy()
        temp=proc_swath_return(Ph, C, P, burst, D_L1.K_smooth_phase, dYdPhi, phase_gap_size,
                               C_threshold=Cmin, max_gap=max_gap,
                               bridge_phase_jumps=bridge_phase_jumps)
        if temp is not None:
            D_sw += temp
    D_sw = pc.data().from_list(D_sw)
    return D_sw

def calc_smooth_phase(Ph, C, P, K):
    
    
    
    #eliminate low-signal high-coherence sections (where we suspect that part 
    # of the burst has no signal from one RX chain);
    Cbad=np.convolve( (C>0.995) | ((C>0.900) & (P<2e-17)), np.ones(7), mode='same')>0;
    C[Cbad]=0;
 
    Phc=np.exp(1j*Ph)
    Cw=np.convolve(C, K, mode='same')
    Phs=np.angle(np.convolve(Phc*C, K,mode='same')/Cw);
    Cs=np.convolve(C*C, K,mode='same')/Cw
    
    return Phs, Cs


def label_segments(mask, phase_unwrapped, phase_gap_size, max_gap=0, bridge_phase_jumps=False):
    '''
    Label the runs of True samples in mask, optionally merging runs separated by small gaps.

    Parameters
    ----------
    mask : numpy array of bool
        samples that may be part of a segment.
    phase_unwrapped : numpy array
        unwrapped (smoothed) phase for the whole waveform, not masked.
    phase_gap_size : float
        largest sample-to-sample phase change allowed within a segment.
    max_gap : int, optional
        runs separated by up to max_gap samples are merged into one segment.
        The default (0) merges nothing.  The MATLAB code merged runs separated
        by up to 4 samples (a difference of up to 5 between sample numbers).
    bridge_phase_jumps : bool, optional
        If False (default), a gap is merged only if the phase is continuous
        across it (i.e. only gaps due to low coherence are merged).  If True,
        gaps due to phase jumps are merged as well, as in the MATLAB code.

    Returns
    -------
    label : numpy array of int
        segment number for each sample, -1 where mask is False.  Samples in the
        gaps between merged runs keep a label of -1.
    '''
    mask = np.asarray(mask, dtype=bool)
    label = np.zeros(mask.shape, dtype=int)-1
    starts = np.flatnonzero(mask & ~np.concatenate([[False], mask[:-1]]))
    ends = np.flatnonzero(mask & ~np.concatenate([mask[1:], [False]]))
    seg = -1
    for count, (i0, i1) in enumerate(zip(starts, ends)):
        merge = False
        if count > 0 and (i0 - ends[count-1] - 1) <= max_gap:
            if bridge_phase_jumps:
                merge = True
            else:
                dPhi = np.diff(phase_unwrapped[ends[count-1]:i0+1])
                # (NaN values in dPhi count as discontinuities)
                merge = bool(np.all(np.abs(dPhi) < phase_gap_size))
        if not merge:
            seg += 1
        label[i0:i1+1] = seg
    return label


def proc_swath_return(Ph0, C0, P, burst,  K,  dYdphi,  phase_gap_size, C_threshold=0.75,
                      max_gap=0, bridge_phase_jumps=False, DEBUG=False):

    # make the smoothed phase for this return
    Phs, Cs = calc_smooth_phase(Ph0, C0, P, K)

    # find regions where C is greater than the threshold
    mask = np.convolve(Cs > C_threshold, np.ones(5), mode='same')>2;

    # unwrap the phase to look for discontinuities
    phase_unwrapped = np.unwrap(Phs)
    temp = phase_unwrapped.copy()
    temp[mask==0] = np.nan

    # find segments with continuous phase
    dPhi = np.diff(temp)
    continuous_phase = np.zeros_like(Ph0, dtype=bool)
    continuous_phase[:-1] = np.isfinite(dPhi) & (np.abs(dPhi) < phase_gap_size)

    mask[continuous_phase==0]=0

    # label is a segment number for each sample, -1 where mask == 0
    label = label_segments(mask, phase_unwrapped, phase_gap_size,
                           max_gap=max_gap, bridge_phase_jumps=bridge_phase_jumps)

    seg_count=-1

    max_ind = np.argmax(P)

    D=[];
    for val in range(label.max()+1):
        ind = np.flatnonzero(label==val)
        # skip small regions
        if len(ind) < 20:
            continue

        # skip segments that contain the waveform maximum [NOT IN MATLAB]
        if max_ind >= ind[0] and max_ind <= ind[-1]:
            continue
        seg_count += 1
        # unwrap, starting at the 10th sample (avoids edge problems)
        Ph_seg = np.nan+np.zeros_like(ind)
        Ph_seg[10:] = np.unwrap(Phs[ind[10:]]);
        Ph_seg[10::-1] = np.unwrap(Phs[ind[10::-1]]);
        delta_amb=Ph_seg-Phs[ind];
        D += [pc.data().from_dict(dict(
            burst = np.zeros_like(Ph_seg, dtype=int)+burst,
            samp = ind,
            phase = Ph_seg,
            phase_raw = Ph0[ind]+delta_amb,
            ret_count = seg_count + np.zeros_like(Ph_seg, dtype=int),
            coherence = Cs[ind],   
            coherence_raw = C0[ind],
            power = P[ind]
        ))]
    return D
    
def reduce_swath(D_sw, dYdPhi, damping_weight=1.e-4):

    _, i_BR = pc.unique_by_rows(np.c_[D_sw.burst, D_sw.ret_count], return_dict=True)
    
    iMed, spread, block_N = [], [], []
    
    for count, (BR, i_BR) in enumerate(i_BR.items()):
        if len(i_BR) < 2:
            continue
        i_BR = np.sort(i_BR)
        y_ph = dYdPhi*D_sw.phase[i_BR]
        
        YR=(np.min(y_ph)-50, np.max(y_ph))
        YW=np.ceil((YR[1]-YR[0])/400)*400+50
        y0= np.arange(YR[0], YR[0]+YW, 400)
    
        if len(y0)==2:
            G_h=np.c_[y0[1]-y_ph, y_ph-y0[0]]/(y0[1]-y0[0])
        else:
            G_h = hermite_design_matrix(y_ph, y0).toarray()
        # Damp the deviations of the node values from their mean (as in
        # select_swath_ambiguity_BD.m) so that nodes with no data nearby
        # do not make the fit singular.
        N_nodes = G_h.shape[1]
        G_damp = damping_weight*(np.eye(N_nodes) - 1/N_nodes)
        m = np.linalg.lstsq(np.r_[G_h, G_damp],
                            np.r_[D_sw.h[i_BR], np.zeros(N_nodes)], rcond=None)[0]
        h_est = G_h @ m
        r = D_sw.h[i_BR]-h_est
    
        for delta_x in [0, 200]:
            iMed0, spread0, N0 = med_ind_and_spread_for_segment(y_ph, r, 400, x0=delta_x)
            keep = N0>0
            if np.any(keep):
                iMed += [i_BR[iMed0[keep,:]]]
                spread += [spread0[keep]]
                block_N += [N0[keep]]

    if len(iMed)==0:
        return None
    iMed = np.concatenate(iMed, axis=0)
    spread = np.concatenate(spread, axis=0)
    block_N = np.concatenate(block_N, axis=0)
    D_sw_r = D_sw[iMed]
    for field in D_sw_r.fields:
        setattr(D_sw_r, field, np.mean(getattr(D_sw_r, field), axis=1))
    D_sw_r.assign({'block_h_spread':spread, 'block_count':block_N})
    D_sw_r.__update_size_and_shape__()
    
    return D_sw_r
