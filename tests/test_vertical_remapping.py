"""Unit test of src/vertical_remapping.F90, the conservative remapping of a column to other
levels that boundary extraction (and the CDR depth profiles) use.

Compiles the module with a small driver (tests/additional_files/test_vertical_remapping*.F90) and the
build's compiler settings, and checks what ``monotone`` (the namelist key ``extract_remap_monotone``)
promises: no value outside the range of the source column, so none below zero from a non-negative
one; no new extrema; the column's content kept to round-off; the source values back on the
source's own levels; and nearly the accuracy of the unlimited scheme on a smooth profile."""
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from ._helpers import MAKE_CMD

ROMS_ROOT = Path(os.environ["ROMS_ROOT"])
SRC = ROMS_ROOT / "src"
FILES = ROMS_ROOT / "tests" / "additional_files"
SOURCES = [FILES / "test_vertical_remapping.F90", SRC / "vertical_remapping.F90",
           FILES / "test_vertical_remapping_main.F90"]

MAKEFILE = """include {src}/Makedefs.inc
SOURCES = {names}
remap: $(SOURCES)
\tfor f in $(basename $(SOURCES)); do $(CPP) -P $(CPPFLAGS) -I{src} $$f.F90 > $$f$(PPF90_ext) || exit 1; done
\t$(CFT) $(FFLAGS) -o remap $(addsuffix $(PPF90_ext),$(basename $(SOURCES)))
"""


@pytest.fixture(scope="module")
def remap(tmp_path_factory):
    """``remap(columns)``: the target values of each (monotone, H_src, t_src, H_tgt)."""
    d = tmp_path_factory.mktemp("remap_build")
    for path in SOURCES:
        shutil.copy(path, d)
    (d / "Makefile").write_text(MAKEFILE.format(src=SRC, names=" ".join(p.name for p in SOURCES)))
    res = subprocess.run(f"{MAKE_CMD} remap", shell=True, cwd=d, capture_output=True, text=True)
    assert res.returncode == 0, res.stdout + res.stderr

    def run(columns):
        text = "".join(
            f"{int(mono)} {len(h)} {len(hc)}\n"
            + "".join(" ".join(f"{x:.17e}" for x in a) + "\n" for a in (h, t, hc))
            for mono, h, t, hc in columns
        )
        out = subprocess.run([str(d / "remap")], input=text, capture_output=True, text=True, check=True)
        return [np.array(line.split(), dtype=float) for line in out.stdout.splitlines()]

    return run


def _levels(n: int, depth: float, stretch: float = 5.0) -> np.ndarray:
    """Thicknesses, bottom to surface, of ``n`` levels over ``depth``, thin at the surface."""
    s = np.linspace(-1.0, 0.0, n + 1)
    return np.diff(-depth * np.expm1(-stretch * s) / np.expm1(stretch))


def _middle(h: np.ndarray) -> np.ndarray:
    """Depth (positive) of the middle of each level."""
    return h[::-1].cumsum()[::-1] - h / 2


# profiles of the depth (m) of the levels' middles, over 4000 m
PROFILES = {
    "step": lambda z: np.where(z > 300, 30.0, 0.0),
    "nutricline": lambda z: 40.0 * np.clip((z - 80) / 60, 0, 1),  # zero, then steep
    "oxygen_minimum": lambda z: np.where(abs(z - 700) < 300, 0.0, 200.0),
    "velocity": lambda z: np.where(z < 100, 0.5, np.where(z < 400, -0.2, 0.0)),
}
GRIDS = {"100_to_60": (100, 5.0, 60, 6.0), "40_to_90": (40, 5.0, 90, 3.0), "10_to_6": (10, 5.0, 6, 2.0)}


def _case(profile: str, grid: str):
    n_src, s_src, n_tgt, s_tgt = GRIDS[grid]
    h_src, h_tgt = _levels(n_src, 4000.0, s_src), _levels(n_tgt, 4000.0, s_tgt)
    return h_src, PROFILES[profile](_middle(h_src)), h_tgt


@pytest.mark.parametrize("grid", GRIDS)
@pytest.mark.parametrize("profile", PROFILES)
def test_monotone_bounds_and_content(remap, profile, grid):
    """Within the source's range, no more turning points than the source, content kept."""
    h_src, t_src, h_tgt = _case(profile, grid)
    (t,) = remap([(True, h_src, t_src, h_tgt)])
    eps = 1e-14 * np.abs(t_src).max()  # the two columns' depths agree to round-off
    assert t.min() >= (0 if t_src.min() == 0 else t_src.min() - eps) and t.max() <= t_src.max() + eps

    def turns(a):
        d = np.diff(a)
        d = d[np.abs(d) > 1e-12 * np.abs(a).max()]
        return int((np.sign(d[1:]) != np.sign(d[:-1])).sum())

    assert turns(t) <= turns(t_src)
    content = (h_src * np.abs(t_src)).sum()
    assert abs((h_tgt * t).sum() - (h_src * t_src).sum()) <= 1e-13 * content


def test_unlimited_undershoots(remap):
    """Without ``monotone`` the same profiles go below zero: the case the option is for."""
    lows = remap([(False, *_case(p, "100_to_60")) for p in ("step", "nutricline", "oxygen_minimum")])
    assert all(t.min() < -1e-3 for t in lows), [t.min() for t in lows]


def test_random_columns(remap):
    """Bounds and content for random non-negative columns, on random levels of the same depth."""
    rng = np.random.default_rng(3)
    columns = []
    for _ in range(300):
        h_src, h_tgt = (rng.uniform(0.02, 1.0, rng.integers(6, 80)) for _ in range(2))
        t_src = rng.uniform(0, 1, h_src.size) * (rng.uniform(0, 1, h_src.size) > 0.4)
        columns.append((True, h_src, t_src, h_tgt * h_src.sum() / h_tgt.sum()))
    for (_, h_src, t_src, h_tgt), t in zip(columns, remap(columns), strict=True):
        assert t.min() >= 0 and t.max() <= t_src.max() * (1 + 1e-14)
        np.testing.assert_allclose((h_tgt * t).sum(), (h_src * t_src).sum(), rtol=1e-12)


@pytest.mark.parametrize("profile", PROFILES)
def test_same_levels(remap, profile):
    """On the source's own levels the monotone remapping returns the source."""
    h_src, t_src, _ = _case(profile, "100_to_60")
    (t,) = remap([(True, h_src, t_src, h_src)])
    np.testing.assert_allclose(t, t_src, rtol=0, atol=1e-12 * np.abs(t_src).max())


def test_smooth_profile_accuracy(remap):
    """On a smooth profile (exact cell means) the limiter costs little: both errors stay small."""
    depth, scale = 4000.0, 600.0

    def means(h):
        top = h[::-1].cumsum()[::-1] - h
        return 20 * scale * (np.exp(-top / scale) - np.exp(-(top + h) / scale)) / h

    h_src, h_tgt = _levels(100, depth, 5.0), _levels(60, depth, 6.0)
    exact = means(h_tgt)
    plain, limited = remap([(m, h_src, means(h_src), h_tgt) for m in (False, True)])
    err = {k: np.abs(t - exact).max() for k, t in (("plain", plain), ("limited", limited))}
    print(err)
    assert err["plain"] < 1e-4 and err["limited"] < 1e-2, err
