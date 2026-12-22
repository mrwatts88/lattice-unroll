"""The same-winding support filter (--min-cc-points, --min-cc-traces) on a small synthetic scroll.

    uv run python tests/test_min_cc.py        (pytest finds the same functions)

Four concentric sheets of h and v traces that share voxels where they cross, plus short h traces that lie on
sheet 1 but carry the number of sheet 0 and cross nothing on sheet 0: the case the filter is for.
"""
import json
import tempfile
from pathlib import Path

import numpy as np
import tifffile

from lattice_unroll import lattice

CX = CY = 500.0
BASE = ["--row-step", "20", "--col-step", "20", "--max-spread", "5", "--fill", "0"]


def scroll(strays=True):
    pts, wind, fam = [], [], []

    def add(z, y, x, w, f):
        pts.append(np.stack(np.broadcast_arrays(z, y, x), 1).astype(np.int32)); wind.append(w); fam.append(f)

    for w, r in enumerate((100.0, 120.0, 140.0, 160.0)):
        t = np.linspace(-np.pi, np.pi, int(round(np.pi * r)), endpoint=False)
        x, y = np.rint(CX + r * np.cos(t)), np.rint(CY + r * np.sin(t))
        for z in range(4, 160, 8):
            add(z, y, x, w, 0)
        for i in range(0, len(t), 12):
            add(np.arange(4, 160, 2), y[i], x[i], w, 1)
    if strays:
        t = np.linspace(0.2, 1.0, 40)
        for z in range(24, 88, 8):
            add(z, np.rint(CY + 120 * np.sin(t)), np.rint(CX + 120 * np.cos(t)), 0, 0)
    n = [len(p) for p in pts]
    return np.concatenate(pts), np.repeat(np.arange(len(n), dtype=np.int32), n), np.array(fam, np.int8), np.repeat(np.array(wind), n)


def run(tmp, name, data, *flags, **saved):
    zyx, atom, fam, wind = data
    tmp = Path(tmp)
    np.savez(tmp / "band.npz", zyx=zyx, atom=atom, fam=fam, track=np.arange(len(fam)))
    np.savez(tmp / "wind.npz", wind=wind.astype(np.int16), sense=1, shift=10, **saved)
    (tmp / "axis.json").write_text(json.dumps({"control_points": [{"z": z, "x": CX, "y": CY} for z in (0, 160)]}))
    lattice.main(["unused", str(tmp / "axis.json"), "0", "160", str(tmp / name), "--cache", str(tmp / "band.npz"),
                  "--from-wind", str(tmp / "wind.npz"), *BASE, *flags])
    return {d.name: np.stack([tifffile.imread(d / f"{a}.tif") for a in "xyz"], -1) for d in sorted((tmp / name).glob("s*"))}


NEW = dict(w_near=np.float32(4), atom_cuts=np.empty(0, np.int64))


def test_strays_go_and_the_sheet_stays():
    for flags in (["--min-cc-points", "500"], ["--min-cc-traces", "2"]):
        with tempfile.TemporaryDirectory() as tmp:
            before = run(tmp, "before", scroll(), **NEW)["s010"]
            after = run(tmp, "after", scroll(), *flags, **NEW)["s010"]
        assert (before[..., 0] < 0).any()                  # mixed cells were masked, a hole in a good sheet
        assert (after[..., 0] > 0).all()                   # without the strays the sheet is whole
        assert np.abs(np.hypot(after[..., 0] - CX, after[..., 1] - CY) - 100).max() < 1.5


def test_clean_scroll_is_unchanged():
    with tempfile.TemporaryDirectory() as tmp:
        a = run(tmp, "a", scroll(strays=False), **NEW)
        b = run(tmp, "b", scroll(strays=False), "--min-cc-points", "500", "--min-cc-traces", "2", **NEW)
    assert len(a) == 4 and a.keys() == b.keys()
    assert all(np.array_equal(a[k], b[k]) for k in a)


def test_a_component_counts_points_and_traces():
    atom = np.repeat(np.arange(3, dtype=np.int32), 3)
    args = atom, np.zeros(9, int), np.ones(9, bool), np.array([1]), np.array([4])      # traces 0 and 1 cross
    want = np.arange(9) < 6
    assert np.array_equal(lattice.same_winding_cc_mask(*args, min_cc_traces=2)[0], want)
    assert np.array_equal(lattice.same_winding_cc_mask(*args, min_cc_points=6)[0], want)
    wind = np.repeat([0, 1, 1], 3)                                                      # a crossing between windings is no support
    assert not lattice.same_winding_cc_mask(atom, wind, *args[2:], min_cc_traces=2)[0].any()


def test_from_wind_uses_the_saved_cuts():
    """A trace cut by --split-rounds: its second half has no crossing on the winding it was given."""
    zyx, atom, fam, wind = scroll(strays=False)
    n = int((atom == 0).sum())
    t = np.linspace(0.3, 0.7, 20)
    tail = np.stack([np.full(20, 44.0), np.rint(CY + 120 * np.sin(t)), np.rint(CX + 120 * np.cos(t))], 1).astype(np.int32)
    data = (np.concatenate([zyx[:n], tail, zyx[n:]]), np.concatenate([atom[:n], np.zeros(20, np.int32), atom[n:]]), fam,
            np.concatenate([wind[:n], np.zeros(20, int), wind[n:]]))
    with tempfile.TemporaryDirectory() as tmp:
        cut = run(tmp, "cut", data, "--min-cc-points", "500", w_near=np.float32(4), atom_cuts=np.array([n]))["s010"]
        old = run(tmp, "old", data, "--min-cc-points", "500")["s010"]                   # wind.npz of an older version
    assert (cut[..., 0] > 0).all() and (old[..., 0] < 0).any()


def test_fill_does_not_bridge_two_sheets():
    row = np.array([[0, 0, 0], [20, 0, 0], [np.nan] * 3, [60, 0, 0], [np.nan] * 3, [100, 200, 0]], float)[None]
    out = lattice.fill_rows(row, 2, 40.0)[0]
    assert np.allclose(out[2], [40, 0, 0]) and np.isnan(out[4]).all()        # same sheet: closed, another sheet: left open
    assert np.isfinite(lattice.fill_rows(row, 2)).all()                      # no limit: as before
    wide = np.array([[0, 0, 0], [np.nan] * 3, [np.nan] * 3, [105, 0, 0]], float)[None]
    assert np.allclose(lattice.fill_rows(wide, 2, 40.0)[0, :, 0], [0, 35, 70, 105])      # the limit is per node, not per hole
    assert np.isnan(lattice.fill_rows(wide, 2, 30.0)[0, 1:3]).all()


def test_a_refused_hole_is_not_filled_along_the_column():
    X = np.full((3, 3, 3), np.nan)
    X[:, 0] = [[0, 0, 0], [0, 0, 20], [0, 0, 40]]
    X[0, 1], X[2, 1], X[1, 2] = [20, 0, 0], [20, 0, 40], [140, 0, 20]
    assert np.isnan(lattice.fill_holes(X, 2, 40.0)[1, 1]).all()              # else a step of 120 voxels in row 1
    X[1, 2] = np.nan
    assert np.allclose(lattice.fill_holes(X, 2, 40.0)[1, 1], [20, 0, 20])    # no refusal along the row: closed by the column


def test_a_trace_is_kept_on_both_sides_of_the_seam():
    # trace 0 crosses the seam of the angle after 6 points; only its first part is in a component of 6 + 6 points
    atom, wind = np.repeat([0, 1, 2], [9, 6, 3]).astype(np.int32), np.repeat([0, 1, 0, 1], [6, 3, 6, 3])
    keep = lattice.same_winding_cc_mask(atom, wind, np.ones(18, bool), np.array([1]), np.array([10]), min_cc_points=12)[0]
    assert np.array_equal(keep, atom < 2)                                    # trace 2 has no support and goes


def near_scroll():
    """h traces in slices that the v traces pass 2 voxels beside, so all crossings are near misses"""
    zyx, atom, fam, wind = scroll(strays=False)
    zyx = zyx.copy()
    zyx[:, 1:] = np.rint(zyx[:, 1:] / 4) * 4
    zyx[fam[atom] == 1, 2] += 2
    return zyx, atom, fam, wind


def test_saved_near_misses_count_as_support():
    data = near_scroll()
    with tempfile.TemporaryDirectory() as tmp:
        used = run(tmp, "used", data, "--min-cc-points", "500", **NEW)
        unused = run(tmp, "unused", data, "--min-cc-points", "500", w_near=np.float32(0), atom_cuts=np.empty(0, np.int64))
    n = lambda S: sum(int((s[..., 0] > 0).sum()) for s in S.values())
    assert n(used) > 1.2 * n(unused)


def test_a_solve_and_its_replay_give_the_same_surfaces():
    zyx, atom, fam, wind = scroll()
    # one long h trace steps from the third sheet to the fourth partway, so that --split-rounds has something to cut
    t = np.linspace(-2.5, 2.5, 700)
    r = np.where(t < 0, 140, 160)
    step = np.stack([np.full(700, 84.0), np.rint(CY + r * np.sin(t)), np.rint(CX + r * np.cos(t))], 1).astype(np.int32)
    zyx, atom, fam = np.concatenate([zyx, step]), np.r_[atom, np.full(700, len(fam), np.int32)], np.r_[fam, np.int8(0)]
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        np.savez(tmp / "band.npz", zyx=zyx, atom=atom, fam=fam, track=np.arange(len(fam)))
        (tmp / "axis.json").write_text(json.dumps({"control_points": [{"z": z, "x": CX, "y": CY} for z in (0, 160)]}))
        cmd = lambda out: ["unused", str(tmp / "axis.json"), "0", "160", str(tmp / out), "--cache", str(tmp / "band.npz"), *BASE, "--min-cc-points", "500"]
        lattice.main(cmd("solve") + ["--sense", "1", "--w-cross", "8", "--w-near", "4", "--split-rounds", "2"])
        with np.load(tmp / "solve" / "wind.npz") as f:
            saved = dict(f)
        lattice.main(cmd("replay") + ["--from-wind", str(tmp / "solve" / "wind.npz")])
        files = sorted(p.relative_to(tmp / "solve") for p in (tmp / "solve").glob("s*/*"))
        assert float(saved["w_near"]) == 4 and len(saved["atom_cuts"]) > 0 and len(files) >= 12
        assert all((tmp / "solve" / f).read_bytes() == (tmp / "replay" / f).read_bytes() for f in files)


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print("ok", name)
