"""partit copies int64 variables (roms-tools and xarray files often hold one)."""
import subprocess

import netCDF4
import numpy as np

NX = NY = 10   # rho points of the test grid, split into 2x2 pieces


def _write_source(path):
    """A file with roms-tools-like dimensions and int64 variables of each kind partit treats
    differently: partitioned, partitioned with a record dimension, neither, and record-only.
    Each partitioned int64 variable has a float64 twin with the same values (exact in float64),
    which partit has always copied, so the pieces of the int64 variable can be checked against it."""
    big = 2**40
    with netCDF4.Dataset(path, "w", format="NETCDF4") as ds:
        ds.createDimension("xi_rho", NX)
        ds.createDimension("eta_rho", NY)
        ds.createDimension("xi_u", NX - 1)
        ds.createDimension("time", None)
        ds.createDimension("n", 3)
        idx = np.arange(NX * NY, dtype="i8").reshape(NY, NX)
        ds.createVariable("h", "f8", ("eta_rho", "xi_rho"))[:] = idx + big
        ds.createVariable("h64", "i8", ("eta_rho", "xi_rho"))[:] = idx + big
        idu = np.arange(NY * (NX - 1), dtype="i8").reshape(NY, NX - 1)
        ds.createVariable("u", "f8", ("time", "eta_rho", "xi_u"))
        ds.createVariable("u64", "i8", ("time", "eta_rho", "xi_u"))
        for k in range(2):
            ds["u"][k] = idu + k * 10**12 + 2**50
            ds["u64"][k] = idu + k * 10**12 + 2**50
        ds.createVariable("n64", "i8", ("n",))[:] = [2**62, -5, 7]
        ds.createVariable("r64", "i8", ("time", "n"))
        ds["r64"][0] = [1, 2, 3]
        ds["r64"][1] = [2**33, 5, 6]


def test_partit_copies_int64(tmp_path):
    """partit stopped on an int64 variable ("is of unknown type"). Every piece holds the variable
    with the same values as its float64 twin (partitioned ones) or as the source (the others)."""
    _write_source(tmp_path / "src.nc")
    proc = subprocess.run(["partit", "2", "2", "src.nc"], cwd=tmp_path, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    assert proc.returncode == 0 and "unknown type" not in proc.stdout, proc.stdout
    pieces = sorted(tmp_path.glob("src.?.nc"))
    assert len(pieces) == 4
    with netCDF4.Dataset(tmp_path / "src.nc") as src:
        for piece in pieces:
            with netCDF4.Dataset(piece) as ds:
                for var, twin in (("h64", "h"), ("u64", "u")):
                    assert ds[var].dtype == np.int64, var
                    assert ds[var].shape == ds[twin].shape and ds[var].size > 0, (piece.name, var)
                    assert np.array_equal(ds[var][:], ds[twin][:].astype("i8")), (piece.name, var)
                for var in ("n64", "r64"):
                    assert ds[var].dtype == np.int64, var
                    assert np.array_equal(ds[var][:], src[var][:]), (piece.name, var)
