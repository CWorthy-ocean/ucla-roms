"""Which variables the files hold: the one 'required versus optional' check of make_flux_cor.py and thin_physics.py."""
import netCDF4 as nc


def _held(paths):
    held = {}
    for p in paths:
        with nc.Dataset(p) as d:
            held[p] = set(d.variables)
    return held


def check_variables(paths, required=(), optional=(), why=''):
    """the optional variables that every file holds.

    A required variable missing from a file raises, naming the file and the variable.  An optional variable that some
    files hold and others lack raises too, naming both groups of files: using it for some records and not for others
    would change the result without saying so."""
    held = _held(paths)
    for n in required:
        for p in paths:
            if n not in held[p]:
                raise ValueError(f'{p}: no variable {n!r}' + (f' ({why})' if why else ''))
    present = []
    for n in optional:
        have = [p for p in paths if n in held[p]]
        lack = [p for p in paths if n not in held[p]]
        if have and lack:
            raise ValueError(f'variable {n!r} is in {len(have)} of {len(paths)} files only: in {_names(have)}, '
                             f'missing from {_names(lack)}')
        if have:
            present.append(n)
    return present


def _names(paths, shown=3):
    return ', '.join(paths[:shown]) + (f' and {len(paths) - shown} more' if len(paths) > shown else '')
