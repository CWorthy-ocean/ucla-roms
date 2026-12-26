"""Synthetic stand-ins for the model files the tests need: a grid, a river file and ROMS-like physics history files.

Nothing is downloaded or copied into the repository: ``build(directory)`` writes small deterministic files with the layout
of ucla-roms history, grid and river files (82 x 102 rho points, land along the west edge, open east, south and north
edges, 39 rivers).  The fields are smooth analytic functions of space and time, not a model solution: the correction
tool only needs fields whose flux divergence differs from the saved surface change, so that it has something to correct.

Files (all under ``directory``):

* ``grid.nc``: ``h``, ``pm``, ``pn``, ``mask_rho`` and the vertical-coordinate attributes ``hc``, ``theta_s``, ``theta_b``.
* ``river.nc``: 39 rivers, 12 monthly records, ``river_time`` in days with ``cycle_length``.
* ``phys_3d.nc``: 73 hourly records (6 levels), the physics of the longer tests (a 3-day run).
* ``phys.<date>.nc`` (three files): records every 90 s, 20 levels, the file of the next 6 h starting where the previous
  one ends.  Only record 0 and the last ten records of the first file, and the first few records of the others,
  hold data (the rest of the unlimited dimension is never written, so the files stay small); the tests read only those.
"""
from pathlib import Path

import netCDF4 as nc
import numpy as np

NETA, NXI = 82, 102
DAY = 86400.0
START_DAY = 4383.0                # days since 2000-01-01: 2012-01-01
HC, THETA_S, THETA_B = 250.0, 5.0, 2.0
NRIVER = 39
M2_PERIOD = 44712.0               # s, a semi-diurnal period


def csf(sc, ts, tb):
    """the ROMS stretching curve Cs(sc) (Vtransform 2), written here independently of the tool"""
    csrf = (1.0 - np.cosh(ts * sc)) / (np.cosh(ts) - 1.0)
    return (np.exp(tb * csrf) - 1.0) / (1.0 - np.exp(-tb))


def cs_w(nz):
    sc = (np.arange(nz + 1) - nz) / nz
    out = csf(sc, THETA_S, THETA_B)
    out[0], out[-1] = -1.0, 0.0
    return out


def grid_arrays():
    """h, pm, pn, mask_rho: west edge land, an island, a shelf deepening to the east"""
    j, i = np.mgrid[0:NETA, 0:NXI].astype(float)
    mask = np.ones((NETA, NXI))
    mask[:, :4] = 0.0                                   # land along the west edge
    mask[:2, :45] = 0.0                                 # the south edge is half land
    mask[30:38, 40:48] = 0.0                            # an island
    mask[:, :8] = np.where(np.sin(0.7 * j[:, :8]) > -0.2, mask[:, :8], 0.0)                  # a ragged west coast
    mask[:, :4] = 0.0
    h = 40.0 + 2400.0 * (1.0 - np.exp(-(i - 4.0).clip(0) / 30.0)) * (0.7 + 0.3 * np.cos(2 * np.pi * j / 120.0))
    h = np.where(mask > 0, h, 5.0)
    pm = 5.0e-5 * (1.0 + 0.08 * np.sin(2 * np.pi * i / 90.0))
    pn = 5.0e-5 * (1.0 + 0.06 * np.cos(2 * np.pi * j / 70.0))
    return h, pm, pn, mask


def write_grid(path):
    h, pm, pn, mask = grid_arrays()
    with nc.Dataset(path, 'w') as o:
        o.createDimension('eta_rho', NETA)
        o.createDimension('xi_rho', NXI)
        for name, a, units in (('h', h, 'meter'), ('pm', pm, 'meter-1'), ('pn', pn, 'meter-1'),
                               ('mask_rho', mask, 'land/water (0/1)')):
            v = o.createVariable(name, 'f8', ('eta_rho', 'xi_rho'))
            v.units = units
            v[:] = a
        o.hc, o.theta_s, o.theta_b = HC, THETA_S, THETA_B
    return Path(path)


def write_river(path):
    """39 rivers on land cells of the west coast with a wet neighbour to the east"""
    _, _, _, mask = grid_arrays()
    cells = [(j, i) for j in range(3, NETA - 3) for i in range(1, 12) if mask[j, i] == 0 and mask[j, i + 1] > 0]
    assert len(cells) >= NRIVER, len(cells)
    chosen = [cells[k] for k in np.unique(np.linspace(0, len(cells) - 1, NRIVER).round().astype(int))]
    assert len(chosen) == NRIVER, len(chosen)
    idx = np.zeros((NETA, NXI), 'f4')
    frac = np.zeros((NETA, NXI), 'f4')
    for r, (j, i) in enumerate(chosen, start=1):
        idx[j, i], frac[j, i] = r, 1.0
    rng = np.random.default_rng(3)
    vol = rng.uniform(100.0, 6000.0, (12, NRIVER))
    with nc.Dataset(path, 'w') as o:
        o.createDimension('river_time', 12)
        o.createDimension('nriver', NRIVER)
        o.createDimension('eta_rho', NETA)
        o.createDimension('xi_rho', NXI)
        t = o.createVariable('river_time', 'f8', ('river_time',))
        t.units, t.cycle_length = 'days', 365.25
        t[:] = [15, 45, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349]
        v = o.createVariable('river_volume', 'f8', ('river_time', 'nriver'))
        v.units = 'm^3/s'
        v[:] = vol
        o.createVariable('river_index', 'f4', ('eta_rho', 'xi_rho'))[:] = idx
        o.createVariable('river_fraction', 'f4', ('eta_rho', 'xi_rho'))[:] = frac
    return Path(path)


def fields(t, nz, mask):
    """zeta, ubar, vbar, u, v at time t (s since the physics epoch's start of the run) on the grid; zero on land and at
    faces next to land"""
    j, i = np.mgrid[0:NETA, 0:NXI].astype(float)
    w = 2 * np.pi * t / M2_PERIOD
    zeta = (0.55 * np.sin(w + 2 * np.pi * i / 95.0) * np.cos(np.pi * j / 90.0)
            + 0.25 * np.sin(2 * np.pi * t / DAY + 2 * np.pi * j / 60.0) + 0.05 * t / (3 * DAY)) * mask
    ju, iu = j[:, 1:], i[:, 1:]                               # u points: eta_rho x xi_u
    wet_u = (mask[:, 1:] > 0) & (mask[:, :-1] > 0)
    ubar = (0.30 * np.sin(w + np.pi * iu / 50.0) * np.cos(np.pi * ju / 45.0) + 0.12 * np.cos(2 * np.pi * t / DAY + ju / 9.0)) * wet_u
    jv, iv = j[1:, :], i[1:, :]                               # v points: eta_v x xi_rho
    wet_v = (mask[1:, :] > 0) & (mask[:-1, :] > 0)
    vbar = (0.25 * np.cos(w + np.pi * jv / 41.0 + iv / 30.0) * np.sin(np.pi * iv / 70.0 + 0.4)
            + 0.10 * np.sin(2 * np.pi * t / DAY + iv / 11.0)) * wet_v
    k = np.arange(nz)[:, None, None]
    shear = 1.0 + 0.6 * np.cos(np.pi * (k + 0.5) / nz)        # a vertical profile that differs from the mean
    u = shear * ubar[None] + 0.05 * np.sin(w + k) * wet_u[None]
    v = shear * vbar[None] - 0.04 * np.cos(w + k) * wet_v[None]
    return zeta, ubar, vbar, u, v


def _vars(o, tdim, nz, dtype3):
    sizes = {'eta_rho': NETA, 'xi_rho': NXI, 'xi_u': NXI - 1, 'eta_v': NETA - 1, 's_rho': nz, 's_w': nz + 1}
    for n, s in sizes.items():
        o.createDimension(n, s)
    out = {'zeta': o.createVariable('zeta', 'f8', (tdim, 'eta_rho', 'xi_rho')),
           'ubar': o.createVariable('ubar', 'f8', (tdim, 'eta_rho', 'xi_u')),
           'vbar': o.createVariable('vbar', 'f8', (tdim, 'eta_v', 'xi_rho')),
           'u': o.createVariable('u', dtype3, (tdim, 's_rho', 'eta_rho', 'xi_u')),
           'v': o.createVariable('v', dtype3, (tdim, 's_rho', 'eta_v', 'xi_rho'))}
    return out


def write_phys_3d(path, nrec=73, nz=6):
    """hourly physics of a 3-day run: zeta, ubar, vbar, u, v and the tracer-like AKs, temp, salt that thin_physics copies"""
    _, _, _, mask = grid_arrays()
    with nc.Dataset(path, 'w') as o:
        o.partition = np.array([0, 1, 1, 1], 'i4')
        o.createDimension('time', None)
        tv = o.createVariable('ocean_time', 'f8', ('time',))
        tv.units, tv.long_name = 'days', 'Time since 2000/01/01'
        v = _vars(o, 'time', nz, 'f4')
        extra = {'AKs': o.createVariable('AKs', 'f4', ('time', 's_w', 'eta_rho', 'xi_rho')),
                 'temp': o.createVariable('temp', 'f4', ('time', 's_rho', 'eta_rho', 'xi_rho')),
                 'salt': o.createVariable('salt', 'f4', ('time', 's_rho', 'eta_rho', 'xi_rho'))}
        for k in range(nrec):
            t = k * 3600.0
            tv[k] = START_DAY + k / 24.0
            for name, a in zip(('zeta', 'ubar', 'vbar', 'u', 'v'), fields(t, nz, mask)):
                v[name][k] = a
            extra['AKs'][k] = 1e-4 * (1.0 + np.sin(t / 5000.0))
            extra['temp'][k] = 15.0 + np.cos(t / 90000.0)
            extra['salt'][k] = 35.0 + 0.1 * np.sin(t / 70000.0)
    return Path(path)


def write_phys_90s(path, first_s, written, nrec=240, nz=20):
    """a history file of nrec records every 90 s from first_s seconds after the start of the run, with the time of every
    record but data only in the records `written` (the rest of the unlimited dimension is never written)"""
    _, _, _, mask = grid_arrays()
    with nc.Dataset(path, 'w') as o:
        o.theta_s, o.theta_b, o.hc, o.Cs_w = THETA_S, THETA_B, HC, cs_w(nz)
        o.createDimension('time', None)
        tv = o.createVariable('ocean_time', 'f8', ('time',))
        tv.units, tv.long_name = 'days', 'Time since 2000/01/01'
        v = _vars(o, 'time', nz, 'f8')
        tv[:nrec] = START_DAY + (first_s + 90.0 * np.arange(nrec)) / DAY
        for k in written:
            for name, a in zip(('zeta', 'ubar', 'vbar', 'u', 'v'), fields(first_s + 90.0 * k, nz, mask)):
                v[name][k] = a
    return Path(path)


def build(directory):
    """write every synthetic file under `directory`; returns the paths"""
    d = Path(directory)
    d.mkdir(parents=True, exist_ok=True)
    paths = {'grid': write_grid(d / 'grid.nc'), 'river': write_river(d / 'river.nc'),
             'phys': write_phys_3d(d / 'phys_3d.nc')}
    paths['phys2'] = [write_phys_90s(d / 'phys.20120101000000.nc', 0.0, [0, *range(230, 240)]),
                      write_phys_90s(d / 'phys.20120101060000.nc', 21600.0, range(0, 10)),
                      write_phys_90s(d / 'phys.20120101120000.nc', 43200.0, range(0, 5))]
    return paths
