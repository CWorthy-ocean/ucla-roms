"""flux_cor: barotropic flux correction for the offline driver (README.md in the parent folder)."""
import time

__version__ = '1.0'


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, flush=True)
