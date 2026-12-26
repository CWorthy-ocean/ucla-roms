"""Many physics files, cadence selection, thin_physics."""
import netCDF4 as nc
import numpy as np
import pytest
from helpers import (PHYS90_FILES, GRID, PHYS, START, cli, read_cor, same_arrays, validate_cor_file, write_phys)

import make_flux_cor
import thin_physics
from fluxcor import config



def split_files(tmp_path, a):
    """records 0..12 in three files that differ in time dimension name and time units"""
    return [write_phys(tmp_path / 'a.nc', a, range(0, 5), tdim='time', units='days'),
            write_phys(tmp_path / 'b.nc', a, range(5, 9), tdim='ocean_dim', units='hours'),
            write_phys(tmp_path / 'c.nc', a, range(9, 13), tdim='rec', units='seconds')]


def test_three_files_equal_one_file_in_any_order(tmp_path, gom13):
    single = write_phys(tmp_path / 'single.nc', gom13, range(13))
    parts = split_files(tmp_path, gom13)
    runs = {}
    for name, phys in (('single', [single]), ('abc', parts), ('cba', parts[::-1]),
                       ('glob', [str(tmp_path / '[abc].nc')]), ('twice', parts + parts[:1])):
        out = tmp_path / f'cor_{name}.nc'
        make_flux_cor.main(cli(out, phys, '--check'))
        runs[name] = read_cor(out)
    assert np.abs(runs['single']['du_cor0']).max() > 1.0
    for name in ('abc', 'cba', 'glob', 'twice'):
        same_arrays(runs['single'], runs[name], rel=1e-12)


def test_overlapping_files_are_duplicates(tmp_path, gom13):
    a = write_phys(tmp_path / 'a.nc', gom13, range(0, 6))
    b = write_phys(tmp_path / 'b.nc', gom13, range(5, 9))
    with pytest.raises(ValueError, match=r'duplicate physics times.*record 5 of .*a\.nc and record 0 of .*b\.nc'):
        make_flux_cor.main(cli(tmp_path / 'x.nc', [a, b]))


def test_three_files_of_90s_records(tmp_path):
    """records every 90 s in three joined files; the run crosses the first file boundary (record 240 = 21600 s)"""
    start, end = START + 236 * 90, START + 244 * 90
    sel = ['--start', start, '--end', end]
    runs = {}
    for name, order in (('fwd', PHYS90_FILES), ('rev', PHYS90_FILES[::-1])):
        out = tmp_path / f'cor_{name}.nc'
        stats = make_flux_cor.main(cli(out, order, *sel, '--check', dt=90, river=None))
        assert stats['check']['dz_all'] <= 1e-10 and len(stats['intervals']) == 8
        assert validate_cor_file(out, 90.0, 8, start) == 9
        runs[name] = read_cor(out)
    same_arrays(runs['fwd'], runs['rev'], rel=1e-12)
    thin = tmp_path / 'thin.nc'
    used = thin_physics.main(['--phys', str(PHYS90_FILES[0]), '--phys', str(PHYS90_FILES[1]), '--start', str(start),
                              '--end', str(end), '--out', str(thin)])
    assert [r.k for r in used] == list(range(236, 240)) + list(range(0, 5))
    out = tmp_path / 'cor_thin.nc'
    make_flux_cor.main(cli(out, thin, *sel, dt=90, river=None))
    same_arrays(runs['fwd'], read_cor(out), rel=1e-12)


def test_vertical_coordinate_attributes(tmp_path, gom13):
    # the three 90 s files carry hc, theta_s, theta_b and Cs_w
    start, end = START + 236 * 90, START + 238 * 90
    sel = ['--start', start, '--end', end]
    make_flux_cor.main(cli(tmp_path / 'ok.nc', PHYS90_FILES[0], *sel, dt=90, river=None))
    with pytest.raises(ValueError, match=r'global Cs_w differs'):
        make_flux_cor.main(cli(tmp_path / 'bad.nc', PHYS90_FILES[0], *sel, '--theta-s', 6.0, dt=90, river=None))
    # a grid without those attributes: the physics file's attributes are the fallback; none at all is an error
    bare = tmp_path / 'bare_grid.nc'
    with nc.Dataset(GRID) as src, nc.Dataset(bare, 'w') as o:
        for n in ('eta_rho', 'xi_rho'):
            o.createDimension(n, len(src.dimensions[n]))
        for v in ('h', 'pm', 'pn', 'mask_rho'):
            o.createVariable(v, src[v].dtype, src[v].dimensions)[:] = src[v][:]
    make_flux_cor.main(cli(tmp_path / 'fb.nc', PHYS90_FILES[0], *sel, dt=90, river=None, grid=bare))
    same_arrays(read_cor(tmp_path / 'fb.nc'), read_cor(tmp_path / 'ok.nc'), rel=1e-12)
    p = write_phys(tmp_path / 'p.nc', gom13, range(3))
    with pytest.raises(ValueError, match='hc is in neither'):
        make_flux_cor.main(cli(tmp_path / 'none.nc', p, grid=bare))
    make_flux_cor.main(cli(tmp_path / 'none.nc', p, '--hc', '250', '--theta-s', '5', '--theta-b', '2', grid=bare))
    make_flux_cor.main(cli(tmp_path / 'ref.nc', p))
    same_arrays(read_cor(tmp_path / 'none.nc'), read_cor(tmp_path / 'ref.nc'), rel=1e-12)


def select(*argv):
    args = thin_physics.build_parser().parse_args(['--out', 'unused.nc', '--phys', str(PHYS), *map(str, argv)])
    return config.select_physics(args)[4]


def test_cadence_selection_on_gom_3d():
    assert [r.k for r in select('--cadence', '6h')] == list(range(0, 73, 6))
    assert [r.k for r in select('--cadence', '1d')] == [0, 24, 48, 72]
    assert [r.k for r in select('--cadence', '7200')] == list(range(0, 73, 2))
    assert [r.k for r in select()] == list(range(73))
    # t0 is the last record at or before --start, not the start itself
    assert [r.k for r in select('--cadence', '6h', '--start', START + 2.5 * 3600)] == [2, 8, 14, 20, 26, 32, 38, 44, 50, 56, 62, 68]
    assert [r.k for r in select('--cadence', '6h', '--start', '2012-01-01T07:00:00', '--end', '2012-01-02')] == [7, 13, 19, 25]
    with pytest.raises(ValueError, match='needs a physics record at t = 378696600'):
        select('--cadence', '5400')                                       # 1.5 h: every other target is not a record
    with pytest.raises(ValueError, match=r'needs a physics record at t = 378968400\.000 s \(record 11'):
        select('--cadence', '7h', '--end', START + 72 * 3600)           # covering 72 h takes the 77 h record
    with pytest.raises(ValueError, match='ends at'):
        select('--end', START + 80 * 3600)


def test_thin_physics_holds_exactly_the_selected_records(tmp_path):
    out = tmp_path / 'thin.nc'
    used = thin_physics.main(['--phys', str(PHYS), '--cadence', '12h', '--out', str(out)])
    ks = [r.k for r in used]
    assert ks == [0, 12, 24, 36, 48, 60, 72]
    with nc.Dataset(PHYS) as s, nc.Dataset(out) as o:
        assert o.data_model == 'NETCDF4'
        assert len(o.dimensions['time']) == 7 and o.dimensions['time'].isunlimited()
        assert set(o.variables) == {'ocean_time', 'zeta', 'ubar', 'vbar', 'u', 'v', 'AKs', 'temp', 'salt'}
        assert np.array_equal(o['ocean_time'][:], s['ocean_time'][:][ks])
        assert o['ocean_time'].units == 'days' and o['ocean_time'].long_name == s['ocean_time'].long_name
        for n in ('zeta', 'u', 'AKs', 'temp'):
            assert np.array_equal(np.array(o[n][:]), np.array(s[n][ks]), equal_nan=True)
            assert o[n].shape[1:] == s[n].shape[1:] and o[n].dimensions == s[n].dimensions
        assert o.ncattrs() == s.ncattrs() and list(o.partition) == list(s.partition)
    # the same selection feeds the correction: the thinned file and the cadence option give the same file
    a, b = tmp_path / 'a.nc', tmp_path / 'b.nc'
    make_flux_cor.main(cli(a, PHYS, '--cadence', '12h'))
    make_flux_cor.main(cli(b, out))
    same_arrays(read_cor(a), read_cor(b), rel=1e-12)
    with pytest.raises(FileExistsError):
        thin_physics.main(['--phys', str(PHYS), '--cadence', '12h', '--out', str(out)])
    with pytest.raises(ValueError, match=r"no variable 'swflx'"):
        thin_physics.main(['--phys', str(PHYS), '--vars', 'zeta,swflx', '--out', str(tmp_path / 'v.nc')])
    sub = tmp_path / 'sub.nc'
    thin_physics.main(['--phys', str(PHYS), '--vars', 'zeta,u,v', '--start', str(START + 3600), '--end', str(START + 10800),
                       '--out', str(sub)])
    with nc.Dataset(sub) as o:
        assert set(o.variables) == {'ocean_time', 'zeta', 'u', 'v'} and len(o.dimensions['time']) == 3


def test_files_with_different_levels_are_refused(tmp_path, gom13):
    few = dict(gom13, u=gom13['u'][:, :3], v=gom13['v'][:, :3])
    a = write_phys(tmp_path / 'a.nc', gom13, range(0, 5))
    b = write_phys(tmp_path / 'b.nc', few, range(5, 9))
    with pytest.raises(ValueError, match=r'b\.nc: u has 3 levels, the vertical coordinate has N = 6'):
        make_flux_cor.main(cli(tmp_path / 'x.nc', [a, b], '--open', 'ESN'))
    out = tmp_path / 'thin.nc'
    with pytest.raises(ValueError, match=r'b\.nc: u is'):
        thin_physics.main(['--phys', str(a), '--phys', str(b), '--out', str(out)])
    assert not out.exists()                                  # a failed thinning leaves nothing that blocks a retry
