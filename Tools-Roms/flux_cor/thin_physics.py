#!/usr/bin/env python3
"""Copy the physics records make_flux_cor.py uses at a given cadence into ONE new netCDF4 file.

The offline run must be given a physics product holding exactly the records the correction was made from; this selects
them by the same rule as make_flux_cor.py (--phys, --start, --end, --cadence): the records at t0 + n*cadence, t0 the last
record at or before --start.  Variable attributes, global attributes and the time variable's units are kept.  An
existing --out is never overwritten.
The product is written as OUT.partial and given the name OUT (by a hard link, which never replaces a file) when complete;
a failed run removes the .partial it wrote, a .partial left by a killed run is written over by the next one.  It must hold
u and v, or ubar and vbar.
"""
import argparse
import os

import netCDF4 as nc
import numpy as np

from fluxcor import config, disk, log
from fluxcor.disk import check_free_disk
from fluxcor.timeaxis import UNIT_SECONDS, time_scale
from fluxcor.variables import check_variables

DEFAULT_VARS = 'zeta,ubar,vbar,u,v,AKs,temp,salt,swflx'


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    config.add_selection_arguments(p)
    p.add_argument('--out', required=True, help='new file to write (must not exist)')
    p.add_argument('--vars', help=f'comma-separated variables to copy (default {DEFAULT_VARS}, those the files hold)')
    disk.add_argument(p)
    return p


def _chosen_vars(args, paths):
    """the variables to copy.  zeta is always needed.  Explicit --vars must all be in every file; of the default list
    those that every file holds are copied (a variable held by some files only is an error: the thinned file would hold
    it for some records and not for others)."""
    explicit = args.vars is not None
    names = [n.strip() for n in (args.vars or DEFAULT_VARS).split(',') if n.strip()]
    if 'zeta' not in names:
        raise ValueError(f'--vars {args.vars!r} has no zeta: the correction needs the saved zeta')
    if explicit:
        check_variables(paths, required=names)
        return names
    present = check_variables(paths, required=('zeta',), optional=[n for n in names if n != 'zeta'])
    return [n for n in names if n == 'zeta' or n in present]


FLUX_PAIRS = (('u', 'v'), ('ubar', 'vbar'))


def _check_flow(names):
    """the product must carry a flow the correction and the offline run can use: u and v, or ubar and vbar"""
    if any(a in names and b in names for a, b in FLUX_PAIRS):
        return
    half = [f'{a} without {b}' for x, y in FLUX_PAIRS for a, b in ((x, y), (y, x)) if a in names and b not in names]
    if half:
        raise ValueError(f'the variables to copy ({", ".join(names)}) hold no complete flow pair: {" and ".join(half)} (the '
                         f'product needs u and v, or ubar and vbar)')
    raise ValueError(f'the variables to copy ({", ".join(names)}) hold none of u, v, ubar, vbar: the product would carry no '
                     f'flow for the correction or the offline run')


def _estimate_bytes(first, names, time_name, nrecords):
    """bytes of the records to copy: every chosen variable and the time variable, at the size of the first file's"""
    per_record = sum(int(np.prod(first[n].shape[1:], dtype=np.int64)) * first[n].dtype.itemsize
                     for n in [time_name] + names)
    return per_record * nrecords


def _publish(partial, out):
    """give the finished `partial` the name `out` without ever replacing a file that is there: os.replace would
    clobber an OUT created after the start check, a hard link cannot (an error then; the partial is removed by the caller)"""
    try:
        os.link(partial, out)
    except FileExistsError:
        raise FileExistsError(f'{out} was created while thin_physics was writing; it never overwrites, so the product is '
                              f'not kept (nothing of {out} was changed)') from None
    except OSError:                                # a filesystem without hard links: check, then rename (a small race)
        if os.path.exists(out):
            raise FileExistsError(f'{out} was created while thin_physics was writing; it never overwrites') from None
        os.rename(partial, out)
        return
    os.unlink(partial)


def thin(args):
    if os.path.exists(args.out):
        raise FileExistsError(f'{args.out} exists; thin_physics never overwrites')
    used = config.select_physics(args)[-1]
    paths = list(dict.fromkeys(r.path for r in used))
    names = _chosen_vars(args, paths)
    _check_flow(names)
    first = nc.Dataset(paths[0])
    first.set_auto_mask(False)
    partial = args.out + '.partial'            # a killed run leaves this behind; the next run writes over it
    wrote = False
    try:
        scale0 = time_scale(first, args.time_name, args.time_units, paths[0])
        tdim = first[args.time_name].dimensions[0]
        nbytes = _estimate_bytes(first, names, args.time_name, len(used))
        check_free_disk(args.out, nbytes, 'the thinned physics', enabled=not args.no_disk_check)
        out = nc.Dataset(partial, 'w', format='NETCDF4')
        wrote = True
        try:
            out.setncatts({a: first.getncattr(a) for a in first.ncattrs()})
            out.createDimension(tdim, None)
            shapes = {}
            for n in [args.time_name] + names:
                v = first[n]
                if v.dimensions[0] != tdim:
                    raise ValueError(f'{paths[0]}: {n} does not have {tdim} as its first dimension')
                shapes[n] = v.dimensions
                for dim, size in zip(v.dimensions[1:], v.shape[1:]):
                    if dim not in out.dimensions:
                        out.createDimension(dim, size)
                fill = v.getncattr('_FillValue') if '_FillValue' in v.ncattrs() else None
                o = out.createVariable(n, v.dtype, v.dimensions, fill_value=fill)
                o.setncatts({a: v.getncattr(a) for a in v.ncattrs() if a != '_FillValue'})
            if 'units' not in out[args.time_name].ncattrs():
                out[args.time_name].units = {sec: name + 's' for name, sec in UNIT_SECONDS}[scale0]
            d, d_path, scale = None, None, None
            for i, rec in enumerate(used):
                if rec.path != d_path:
                    if d is not None:
                        d.close()
                    d, d_path = nc.Dataset(rec.path), rec.path
                    d.set_auto_mask(False)
                    scale = time_scale(d, args.time_name, args.time_units, rec.path)
                if rec.path != paths[0]:
                    for n in names:
                        if d[n].dimensions[1:] != shapes[n][1:] or d[n].shape[1:] != first[n].shape[1:]:
                            raise ValueError(f'{rec.path}: {n} is {d[n].dimensions} {d[n].shape}, the first file has '
                                             f'{shapes[n]} {first[n].shape}')
                t_raw = d[args.time_name][rec.k]
                out[args.time_name][i] = t_raw if scale == scale0 else rec.t / scale0
                for n in names:
                    out[n][i] = d[n][rec.k]
            d.close()
        finally:
            if out.isopen():
                out.close()
        _publish(partial, args.out)
        wrote = False
    finally:
        first.close()
        if wrote and os.path.exists(partial):
            os.remove(partial)                     # only the file this run wrote, never a half-written product under OUT
    log(f'wrote {args.out}: {len(used)} records ({names}) t = {used[0].t} .. {used[-1].t} s')
    return used


def main(argv=None):
    return thin(build_parser().parse_args(argv))


if __name__ == '__main__':
    main()
