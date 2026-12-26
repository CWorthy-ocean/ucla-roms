import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))      # Tools-Roms/flux_cor (fluxcor, make_flux_cor, thin_physics)

import pytest

from helpers import load_gom


@pytest.fixture(scope='session')
def gom13():
    """the first 13 records (12 h) of the synthetic hourly physics (synthetic_data.py)"""
    return load_gom(13)
