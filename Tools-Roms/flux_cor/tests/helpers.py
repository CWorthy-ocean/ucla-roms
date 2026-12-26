"""Shared test helpers: synthetic grid, river and physics files (synthetic_data.py), small physics files cut from them, and
the output validator."""
import atexit
import shutil
import tempfile
from pathlib import Path

import netCDF4 as nc
import numpy as np
import pytest
import synthetic_data

HERE = Path(__file__).resolve().parent
FLUX_COR = HERE.parent                      # Tools-Roms/flux_cor
README = FLUX_COR / 'README.md'

_DATA_DIR = tempfile.mkdtemp(prefix='flux_cor_test_data_')       # synthetic grid, rivers and physics (synthetic_data.py)
atexit.register(shutil.rmtree, _DATA_DIR, ignore_errors=True)
_FILES = synthetic_data.build(_DATA_DIR)
GRID = _FILES['grid']
PHYS = _FILES['phys']                       # 73 hourly records
RIVER = _FILES['river']
PHYS90_FILES = _FILES['phys2']                # three files of 90 s records, 6 h apart

DAY = 86400.0
START = 4383.0 * DAY                  # first record of the synthetic hourly physics (s)
DIMS = {'zeta': ('t', 'eta_rho', 'xi_rho'), 'ubar': ('t', 'eta_rho', 'xi_u'), 'vbar': ('t', 'eta_v', 'xi_rho'),
        'u': ('t', 's_rho', 'eta_rho', 'xi_u'), 'v': ('t', 's_rho', 'eta_v', 'xi_rho')}


def load_gom(nrec):
    """the first nrec records of the synthetic hourly 3-D physics as arrays, plus their times in days"""
    with nc.Dataset(PHYS) as d:
        d.set_auto_mask(False)
        a = {n: np.array(d[n][:nrec]) for n in DIMS}
        a['t_days'] = np.array(d['ocean_time'][:nrec])
    return a


def write_phys(path, a, recs, tdim='time', units='days', shift_days=0.0, drop=(), swflx=None, swunits='meter second-1',
               swname='swflx', time_attr=True, units_text=None, seconds_round=False, t_offset_s=None):
    """a physics file of records `recs` of the arrays a, with the time dimension named tdim, time in `units` shifted by
    shift_days, variables in `drop` left out, and optionally swflx (an array over the records)"""
    recs = list(recs)
    scale = {'days': 1.0, 'hours': 24.0, 'seconds': DAY}[units]
    t = (a['t_days'][recs] + shift_days) * scale
    if seconds_round:
        t = np.round(t)
    if t_offset_s is not None:
        t = t + np.asarray(t_offset_s) / DAY * scale
    with nc.Dataset(path, 'w') as o:
        o.createDimension(tdim, None)
        sizes = {'eta_rho': 82, 'xi_rho': 102, 'xi_u': 101, 'eta_v': 81, 's_rho': a['u'].shape[1]}
        for n, s in sizes.items():
            o.createDimension(n, s)
        tv = o.createVariable('ocean_time', 'f8', (tdim,))
        if time_attr:
            tv.units = units_text or units
        tv[:] = t
        for n, dims in DIMS.items():
            if n not in drop:
                o.createVariable(n, 'f8', (tdim,) + dims[1:])[:] = a[n][recs]
        if swflx is not None:
            v = o.createVariable(swname, 'f8', (tdim, 'eta_rho', 'xi_rho'))
            v.units = swunits
            v[:] = swflx
    return Path(path)


def copy_without(src, dst, drop):
    """a copy of the netCDF file src without the variables in `drop`"""
    with nc.Dataset(src) as a, nc.Dataset(dst, 'w') as b:
        b.setncatts({n: a.getncattr(n) for n in a.ncattrs()})
        for n, d in a.dimensions.items():
            b.createDimension(n, None if d.isunlimited() else len(d))
        for n, v in a.variables.items():
            if n in drop:
                continue
            o = b.createVariable(n, v.dtype, v.dimensions)
            o.setncatts({k: v.getncattr(k) for k in v.ncattrs() if k != '_FillValue'})
            o[:] = v[:]
    return Path(dst)


def synth_sw(t_s, scale=1e-7):
    """a smooth P - E field (m/s) of the synthetic grid at time t_s seconds (a different field at every time)"""
    yy, xx = np.mgrid[0:82, 0:102]
    return scale * np.cos(2 * np.pi * t_s / 25000.0 + 2 * np.pi * xx / 40.0) * np.cos(2 * np.pi * yy / 55.0 + 0.3 + t_s / 90000.0)


def write_swflx(path, times_s, scale=1e-7, name='swflx', tvar='ocean_time', tdim='time', tunits='seconds', units='meter second-1',
                factor=1.0, field=synth_sw):
    """a file holding only the swflx variable, on its own time axis: records at times_s (seconds), time variable tvar in
    tunits (None: no units attribute), swflx = factor * field(t) with the units attribute `units` (None: no attribute)"""
    scale_t = {'seconds': 1.0, 'hours': 3600.0, 'days': DAY}.get(tunits, 1.0)
    with nc.Dataset(path, 'w') as o:
        o.createDimension(tdim, None)
        o.createDimension('eta_rho', 82)
        o.createDimension('xi_rho', 102)
        tv = o.createVariable(tvar, 'f8', (tdim,))
        if tunits is not None:
            tv.units = tunits
        tv[:] = np.asarray(times_s) / scale_t
        v = o.createVariable(name, 'f8', (tdim, 'eta_rho', 'xi_rho'))
        if units is not None:
            v.units = units
        for k, t in enumerate(times_s):
            v[k] = factor * field(t, scale)
    return Path(path)


def validate_cor_file(path, dt, nsteps, start, extra_attrs=()):
    """what offline_frc.F90 needs of a correction file: names, dims, units, dt, whole-step intervals on the step grid,
    a zero closing record (raises AssertionError otherwise); returns the record count"""
    with nc.Dataset(path) as o:
        assert o.data_model == 'NETCDF3_64BIT_DATA', o.data_model
        assert o.dimensions['cor_time'].isunlimited()
        t = o['cor_time']
        assert t.dtype == np.float64 and t.dimensions == ('cor_time',) and t.units == 'second'
        for k in range(3):
            for name, dims in ((f'du_cor{k}', ('cor_time', 'eta_rho', 'xi_u')), (f'dv_cor{k}', ('cor_time', 'eta_v', 'xi_rho'))):
                v = o[name]
                assert v.dimensions == dims and v.dtype == np.float64 and v.units == 'meter3 second-1', name
        assert abs(float(o.dt) - dt) <= 1e-6
        for a in extra_attrs:
            assert a in o.ncattrs(), a
        ct = np.asarray(t[:])
        steps = (ct - start) / dt
        assert np.abs(steps - np.round(steps)).max() <= 1e-9, 'cor_time not on the step grid'
        assert np.all(ct == start + np.round(steps) * dt), 'cor_time not exact multiples of dt'
        assert np.all(np.diff(np.round(steps)) >= 1), 'an interval is not a whole number of steps'
        assert np.round(steps[0]) == 0 and np.round(steps[-1]) == nsteps
        for k in range(3):
            for n in (f'du_cor{k}', f'dv_cor{k}'):
                assert np.all(np.asarray(o[n][-1]) == 0.0), f'{n} closing record is not zero'
        return len(ct)


def read_cor(path):
    with nc.Dataset(path) as o:
        return {n: np.array(o[n][:]) for n in ['cor_time'] + [f'{p}_cor{k}' for p in ('du', 'dv') for k in range(3)]}


def same_arrays(a, b, rel=1e-12):
    """the correction files agree to rel times the scale of their coefficients"""
    for n in a:
        if n == 'cor_time':
            assert np.array_equal(a[n], b[n]), 'cor_time differs'
            continue
        scale = max(np.abs(a[n]).max(), np.abs(b[n]).max(), 1e-300)
        assert a[n].shape == b[n].shape, n
        assert np.abs(a[n] - b[n]).max() <= rel * scale, (n, np.abs(a[n] - b[n]).max(), scale)


def write_river(path, times_days, volumes, cycle_days=None, units='days'):
    """a river file with the real file's river_index/river_fraction, the given river_time and river_volume"""
    with nc.Dataset(RIVER) as src:
        idx, frac = np.array(src['river_index'][:]), np.array(src['river_fraction'][:])
    with nc.Dataset(path, 'w') as o:
        o.createDimension('river_time', len(times_days))
        o.createDimension('nriver', volumes.shape[1])
        o.createDimension('eta_rho', idx.shape[0])
        o.createDimension('xi_rho', idx.shape[1])
        t = o.createVariable('river_time', 'f8', ('river_time',))
        if units is not None:
            t.units = units
        if cycle_days is not None:
            t.cycle_length = cycle_days
        t[:] = times_days
        o.createVariable('river_volume', 'f8', ('river_time', 'nriver'))[:] = volumes
        o.createVariable('river_index', 'f4', ('eta_rho', 'xi_rho'))[:] = idx
        o.createVariable('river_fraction', 'f4', ('eta_rho', 'xi_rho'))[:] = frac
    return Path(path)


def cli(out, phys, *extra, dt=900, river=RIVER, grid=GRID, flux_from='u'):
    """argv of make_flux_cor.py (default: the synthetic grid, flux from u); phys is one path or a list"""
    a = ['--grid', str(grid), '--out', str(out)]
    if dt is not None:
        a += ['--dt', str(dt)]
    if flux_from is not None:
        a += ['--flux-from', flux_from]
    for p in (phys if isinstance(phys, (list, tuple)) else [phys]):
        a += ['--phys', str(p)]
    if river is not None:
        a += ['--river', str(river)]
    return a + [str(x) for x in extra]
