#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Dec 26 16:21:12 2023

@author: ben
"""

import numpy as np
import pointCollection as pc
import pyproj
from .utils import gaussian
import h5py

# global attributes of the L1b netCDF files kept in CS2_L1.attrs
GLOBAL_ATTRS = ['abs_orbit_start', 'abs_orbit_stop', 'rel_time_acs_node_start', 'rel_time_acs_node_stop',
                'ascending_flag', 'cycle_number', 'rel_orbit_number', 'first_record_lat', 'first_record_lon',
                'last_record_lat', 'last_record_lon', 'first_record_time', 'last_record_time', 'software_version']


def read_global_attrs(filename, names=GLOBAL_ATTRS):
    '''
    Selected global attributes of an L1b netCDF file, as python scalars and strings.
    first/last_record_lat/lon are converted to degrees (the attributes are in
    microdegrees, unlike lat_20_ku and lon_20_ku, which are in units of 1e-7 degrees).
    '''
    out = {}
    with h5py.File(filename, 'r') as h5f:
        for name in names:
            if name not in h5f.attrs:
                continue
            val = h5f.attrs[name]
            if isinstance(val, np.ndarray):
                val = val.ravel()[0] if val.size else None
            if isinstance(val, (bytes, np.bytes_)):
                val = val.decode().strip()
            elif isinstance(val, np.generic):
                val = val.item()
            if name.endswith('_lat') or name.endswith('_lon'):
                val = val*1.e-6
            out[name] = val
    return out


class CS2_L1(object):
    def __init__(self, P=None, C=None, Ph=None, noise_DB=None, sigma_k=4, hemisphere=1):
        self.P=P
        self.C=C
        self.Ph=Ph
        self.N_samps=None
        self.P_noise=None
        # bursts that may be processed (set to False for degraded blocks in from_nc)
        self.burst_ok=None
        if P is not None:
            self.N_samps=P.shape[1]
            self.N_bursts=P.shape[0]
            self.burst_ok=np.ones(self.N_bursts, dtype=bool)
            self.P_noise=self.noise_power(noise_DB)
        self.hemisphere=hemisphere
        self.sigma_k=sigma_k
        self.K_smooth = gaussian(np.arange(-4*sigma_k, 4.01*sigma_k), 0, sigma_k)
        self.K_smooth_phase = gaussian(np.arange(-16, 16.01), 0, 5)
        self.K_smooth_slope = np.convolve(np.array([1, 0, -1])/2, self.K_smooth, mode='full')
        self.six_sigma_pad = np.arange(-np.floor(6*sigma_k), np.floor(6*sigma_k), dtype=int)
        self.Ph_edge_correction = np.convolve(np.ones_like(self.six_sigma_pad, dtype=float), self.K_smooth, mode='same')
        self.data={}
        self.filename=None
        # selected global attributes of the L1b file (see read_global_attrs)
        self.attrs={}

        # constants:
        self.lambda_c = 0.022084  #(m)
        self.baseline = 1.1676    #(m)
        self.h_orbit = 732.e3  #(m, apehelion)
        # nominal conversion from phase to off-nadir distance
        self.dYdPhi = self.h_orbit * self.lambda_c / 2 / np.pi / self.baseline

        # build kernel for parabolic refinement of index location:
        self.parabolic_delta_ind=np.array([-1., 0., 1.])
        G=np.c_[np.ones_like(self.parabolic_delta_ind), self.parabolic_delta_ind, self.parabolic_delta_ind**2]
        self.parabolic_Ginv=np.linalg.inv(G.T @ G) @ G.T
        self.parabolic_delta_ind=self.parabolic_delta_ind.astype(int)
        self.llh2xyz = pyproj.Transformer.from_crs(4326, 4978)
        if self.hemisphere==1:
            self.EPSG=3413
        elif hemisphere==-1:
            self.EPSG=3031
        # spacecraft position and basis vectors
        self.xyz=None

        # EPSG 4326 is latitude, longitude
        xyz_EPSG = 4978   # WGS84 xyz
        self.xforms = dict(
            xyh2xyz = pyproj.Transformer.from_crs(self.EPSG, xyz_EPSG),
            xyz2xyh = pyproj.Transformer.from_crs(xyz_EPSG, self.EPSG),
            xy2ll = pyproj.Transformer.from_crs(self.EPSG, 4326),
            ll2xy = pyproj.Transformer.from_crs(4326, self.EPSG),
            lle2xyz = pyproj.Transformer.from_crs(4326, xyz_EPSG),
        )

    @staticmethod
    def noise_power(noise_DB, min_power=1.e-20, default_power=5.e-17):
        '''
        Convert noise power from dB to linear units.

        Some bursts report (effectively) zero noise power, and the
        -9999.99 dB fill value converts to zero.  As in the MATLAB code
        (pick_slope_BD.m), these are replaced with the median noise power
        of the remaining bursts.
        '''
        with np.errstate(under='ignore', over='ignore', invalid='ignore'):
            P_noise = 10**(np.asarray(noise_DB, dtype=float)/10)
        bad = ~(P_noise > min_power)
        if np.any(bad):
            if np.any(~bad):
                P_noise[bad] = np.median(P_noise[~bad])
            else:
                P_noise[bad] = default_power
        return P_noise

    def xyh2xyz(self, xyh):
        return np.c_[self.xforms['xyh2xyz'].transform(*xyh.T)]

    def xyz2xyh(self, xyz):
        return np.c_[self.xforms['xyz2xyh'].transform(*xyz.T)]

    def lle2xyz(self, lle):
        return np.c_[self.xforms['lle2xyz'].transform(*lle.T)]

    def from_nc(self, filename, sigma_k=4):

        fields_1hz=['iono_cor_01',
         'load_tide_01',
         'mod_dry_tropo_cor_01',
         'mod_wet_tropo_cor_01',
         'ocean_tide_eq_01',
         'pole_tide_01',
         'solid_earth_tide_01']

        fields_20hz = ['alt_20_ku',
         'ind_meas_1hz_20_ku',
         'lat_20_ku',
         'lon_20_ku',
         'flag_mcd_20_ku',
         'noise_power_20_ku',
         'off_nadir_roll_angle_str_20_ku',
         'sat_vel_vec_20_ku',
         'rec_count_20_ku',
         'time_20_ku',
         'transmit_pwr_20_ku',
         'uso_cor_20_ku',
         'window_del_20_ku']

        fields_WF = [ 'ph_diff_waveform_20_ku', 'coherence_waveform_20_ku', 'pwr_waveform_20_ku']
        fields_scale = ['echo_scale_factor_20_ku','echo_scale_pwr_20_ku']

        D_1hz = pc.data().from_h5(filename, fields=fields_1hz)
        D_20hz = pc.data().from_h5(filename, fields=fields_20hz)
        D_WF = pc.data().from_h5(filename, fields=fields_WF)
        D_scale = pc.data().from_h5(filename, fields=fields_scale)

        D_WF.coherence_waveform_20_ku[D_WF.coherence_waveform_20_ku>2]=np.nan
        D_WF.assign(power = D_WF.pwr_waveform_20_ku * D_scale.echo_scale_factor_20_ku[:, None] * (2.**D_scale.echo_scale_pwr_20_ku[:, None]))
        self=CS2_L1( P=D_WF.power,
                 C=D_WF.coherence_waveform_20_ku,
                 Ph=D_WF.ph_diff_waveform_20_ku,
                 noise_DB=D_20hz.noise_power_20_ku,
                 sigma_k = sigma_k,
                 hemisphere=self.hemisphere)
        # Do not process degraded blocks: block_degraded is the most significant bit
        # of flag_mcd (the sign bit of the int32), and the product spec says that these
        # blocks must not be processed.  Also skip bursts with no valid nadir location.
        flag_mcd = np.asarray(D_20hz.flag_mcd_20_ku)
        lat = np.asarray(D_20hz.lat_20_ku, dtype=float)
        self.burst_ok = (flag_mcd >= 0) & np.isfinite(lat) & (lat != 0)
        self.data={'WF':D_WF,'1Hz':D_1hz,'20Hz':D_20hz}
        self.filename=filename
        self.attrs = read_global_attrs(filename)
        self.assign_orbit()
        return self

    def assign_orbit(self):
        '''
        Assign abs_orbit and ascending to each 20-Hz record (in self.data['20Hz']).

        abs_orbit comes from the file's abs_orbit_start and abs_orbit_stop attributes.
        CryoSat-2 orbits are numbered from the ascending node, so if a file spans two
        orbits, the records after the node (rel_time_acs_node_stop seconds before the
        last record) get abs_orbit_stop.  ascending is 1 where the latitude increases
        along the track (northbound), 0 where it decreases.
        '''
        D = self.data['20Hz']
        t = np.asarray(D.time_20_ku, dtype=float)
        orbit = np.zeros(t.size, dtype=np.int32) + int(self.attrs['abs_orbit_start'])
        if int(self.attrs['abs_orbit_stop']) != int(self.attrs['abs_orbit_start']):
            t_node = t[-1] - float(self.attrs['rel_time_acs_node_stop'])
            orbit[t >= t_node] = int(self.attrs['abs_orbit_stop'])
        lat = np.asarray(D.lat_20_ku, dtype=float)
        lat = np.where(lat == 0, np.nan, lat)
        ascending = np.zeros(t.size, dtype=np.int8)
        if t.size > 1:
            good = np.isfinite(lat)
            if np.sum(good) > 1:
                # latitude rate from the valid records (gaps are interpolated over)
                dlat = np.gradient(np.interp(t, t[good], lat[good]), t)
                ascending = (dlat > 0).astype(np.int8)
        D.assign(abs_orbit=orbit, ascending=ascending)

    def get_SC_coords(self):

        D_20hz = self.data['20Hz']

        # a latitude of exactly zero marks a missing location
        D_20hz.lat_20_ku[D_20hz.lat_20_ku == 0] = np.nan
        D_20hz.lon_20_ku[~np.isfinite(D_20hz.lat_20_ku)] = np.nan

        lle=np.c_[D_20hz.lat_20_ku, D_20hz.lon_20_ku, D_20hz.alt_20_ku]
        x_SC = self.lle2xyz(lle)
        # a point 1 km above the SC:
        # nadir vector:
        bvX = x_SC-self.lle2xyz(np.c_[D_20hz.lat_20_ku, D_20hz.lon_20_ku, D_20hz.alt_20_ku+1000])
        bvX /= np.sqrt(np.sum(bvX**2, axis=1))[:, None]

        # satellite velocity vector in ITRF
        vel_hat = D_20hz.sat_vel_vec_20_ku
        vel_hat /= np.sqrt(np.sum(vel_hat**2, axis=1))[:, None]

        # Ellipsoidal velocity vector
        dotXV = np.sum( bvX * vel_hat, axis=1)
        bvY = vel_hat - (bvX * dotXV[:,None])
        bvY /= np.sqrt(np.sum(bvY**2, axis=1))[:, None]

        #cross product of Y vector and X vector to find Z vector
        bvZ = np.c_[bvY[:,1]*bvX[:,2] - bvY[:,2]*bvX[:,1],
             bvY[:,2]*bvX[:,0] - bvY[:,0]*bvX[:,2],
             bvY[:,0]*bvX[:,1] - bvY[:,1]*bvX[:,0]]
        # check that this is the same:
        bvZ = np.cross(bvY, bvX)

        xyh = self.xyz2xyh(x_SC)

        self.xyz=pc.data(columns=3).from_dict(dict(
            bvX=bvX,
            bvY=bvY,
            bvZ=bvZ,
            lle=lle,
            xyh_SC=xyh,
            vel_hat=vel_hat,
            x_SC=x_SC
            ))

        return
