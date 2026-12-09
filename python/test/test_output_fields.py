"""
CS2_proc output fields: delta_time, abs_orbit and ascending, ambiguity and
ambiguity_margin, and the GeoParquet archive tables (CS2_proc.archive)
"""
import numpy as np
import pytest
import pointCollection as pc
import CS2_proc as CS2p


def test_delta_time_from_tai2000():
    # first record of CS_LTA__SIR_SIN_1B_20190310T011022_20190310T011315_E003.nc:
    # time_20_ku 605495459.325196 (TAI=2019-03-10T01:10:59.325196); its UTC time is
    # 2019-03-10T01:10:22.325196 (TAI - 37 s), and GPS - UTC = 18 s in 2019
    utc = (np.datetime64('2019-03-10T01:10:22.325196') - np.datetime64('2018-01-01T00:00:00')) / np.timedelta64(1, 's')
    assert CS2p.delta_time_from_tai2000(605495459.325196) == pytest.approx(utc, abs=1e-6)


@pytest.mark.parametrize('utc, tai_utc', [('2010-07-01T12:00:00', 34), ('2013-02-11T06:30:15.5', 35),
                                          ('2019-03-10T01:10:22.325196', 37)])
def test_year_from_tai2000(utc, tai_utc):
    # time is 2000 + UTC calendar seconds since 2000-01-01 / (365.25 days), as in altimetryFit
    Y = 24*3600*365.25
    s = (np.datetime64(utc) - np.datetime64('2000-01-01T00:00:00')) / np.timedelta64(1, 'us') / 1e6
    t = s + tai_utc
    assert CS2p.year_from_tai2000(t) == pytest.approx(2000 + s/Y, abs=1e-11)
    if tai_utc == 37:
        # altimetryFit's ICESat-2 time from delta_time
        assert CS2p.year_from_tai2000(t) == pytest.approx(
            CS2p.delta_time_from_tai2000(t)/Y + 2018 + 0.5/365.25, abs=1e-11)


def _L1_with_records(t, lat, start=100, stop=100, node_stop=0.):
    D_L1 = CS2p.CS2_L1()
    D_L1.data['20Hz'] = pc.data().from_dict({'time_20_ku': np.asarray(t, dtype=float),
                                             'lat_20_ku': np.asarray(lat, dtype=float)})
    D_L1.attrs = {'abs_orbit_start': start, 'abs_orbit_stop': stop, 'rel_time_acs_node_stop': node_stop}
    D_L1.assign_orbit()
    return D_L1.data['20Hz']


def test_assign_orbit_single_orbit():
    t = np.arange(10.)
    D = _L1_with_records(t, -70e7 - t*1e5)
    assert np.all(D.abs_orbit == 100)
    assert np.all(D.ascending == 0)
    D = _L1_with_records(t, -70e7 + t*1e5)
    assert np.all(D.ascending == 1)


def test_assign_orbit_crossing_node():
    # a file spanning the ascending node: records after the node belong to the next orbit
    t = np.arange(100.)
    lat = -1e7 + t*1e5
    lat[50] = 0     # a missing location (lat == 0) does not change the direction
    D = _L1_with_records(t, lat, start=100, stop=101, node_stop=10.)
    assert np.all(D.abs_orbit[t < 89] == 100) and np.all(D.abs_orbit[t >= 89] == 101)
    assert np.all(D.ascending == 1)


def test_ambiguity_and_margin():
    # two returns of three samples each; the DEM matches ambiguity +1 for the first
    # and -1 for the second
    n = 6
    D0 = pc.data().from_dict({'burst': np.array([0, 0, 0, 1, 1, 1]), 'ret_count': np.zeros(n, dtype=int),
                              'phase': np.zeros(n)})
    DEM = np.full((n, 3), 1000.)
    h = np.zeros((n, 3))
    h[:3] = 1000. + np.array([30., 10., 0.5])
    h[3:] = 1000. + np.array([-2., 40., 50.])
    DA = pc.data().from_dict({'x': np.zeros((n, 3)), 'y': np.zeros((n, 3)), 'h': h, 'DEM': DEM})
    D = CS2p.select_ambiguity(D0, DA)
    D.index(np.argsort(D.burst))
    assert np.all(D.ambiguity[:3] == 1) and np.all(D.ambiguity[3:] == -1)
    assert D.ambiguity_margin[:3] == pytest.approx(10. - 0.5)
    assert D.ambiguity_margin[3:] == pytest.approx(40. - 2.)
    assert D.phase[:3] == pytest.approx(2*np.pi) and D.phase[3:] == pytest.approx(-2*np.pi)


def test_archive_tables(tmp_path):
    pytest.importorskip('altimetryData')
    from CS2_proc import archive
    import pyarrow.parquet as pq
    n = 5
    D = pc.data().from_dict({
        'x': np.linspace(-1e5, 1e5, n), 'y': np.full(n, -1e6), 'h': np.full(n, 2000.), 'burst': np.arange(n),
        'delta_time': np.full(n, 3.e7), 'time': np.full(n, 2019.), 'abs_orbit': np.full(n, 47273),
        'ascending': np.zeros(n, dtype=np.int8), 'ambiguity': np.array([0, 0, 1, -1, 0], dtype=np.int8),
        'ambiguity_margin': np.full(n, 20.), 'DEM': np.full(n, 1999.), 'power': np.full(n, 1e-15),
        'coherence': np.full(n, 0.9), 'phase': np.zeros(n), 'samp': np.full(n, 100.5),
        'range_surf': np.full(n, 7.2e5), 'ret_count': np.zeros(n, dtype=int), 'dPdt_est': np.zeros(n),
        'P_raw': np.full(n, 1e-15)})
    tables, dropped = archive.make_tables({'POCA': D, 'swath': None}, 7, -1)
    assert list(tables) == ['CS2_POCA'] and dropped == {'CS2_POCA': 0}
    t = tables['CS2_POCA']
    assert t.column('granule_id').to_pylist() == [7]*n
    assert t.column('source_index').to_pylist() == list(range(n))
    assert t.column('ambiguity').to_pylist() == [0, 0, 1, -1, 0]
    # ITRF2014 -> ITRF2020: a few mm in Antarctica
    dh = t.column('dh_frame').to_numpy()
    assert np.all(np.abs(dh) < 0.02) and np.allclose(t.column('h').to_numpy() - dh, 2000., atol=1e-3)
    files = archive.write_tables(tables, str(tmp_path), 7, -1)
    assert sum(pq.read_metadata(f).num_rows for f in files) == n
    assert all('/CS2_POCA/native/AA/2018/S' in f for f in files)
    # the data file records the time conventions, with the CS2 source of delta_time
    import json
    from altimetryData import database as db
    out = db.build_database_file(str(tmp_path), 'CS2_POCA', 'native', 'AA', 2018)
    time_meta = json.loads(pq.read_metadata(out).metadata[b'altimetry_data'])['time']
    assert time_meta['column'] == 'delta_time' and 'time_20_ku' in time_meta['source_time']
