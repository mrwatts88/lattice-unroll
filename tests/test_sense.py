"""The winding sense comes from traces that go all the way round, never from traces that only cross the seam of the angle.

    uv run python -m unittest discover tests
"""
import contextlib
import io
import json
import os
import tempfile
import unittest

import numpy as np

from lattice_unroll import lattice

CX = CY = 800


def write_store(folder, sense, turns_per_trace, mirror=False, crumple=0.0):
    """a made spiral of 6 windings, 20 voxels apart: h traces of the given length in 12 slices, and v traces that tie the
    slices. crumple folds all windings alike, so that the traces run steeply outward or inward where they cross the seam"""
    phi = np.arange(0.0, 6 * 2 * np.pi, 0.002)
    r = 300 + 20 * phi / (2 * np.pi) + crumple * np.sin(8 * phi)
    x, y = CX + r * np.cos(sense * phi), CY + r * np.sin(sense * phi)
    if mirror:
        y = 2 * CY - y
    xy = 2 * np.rint(np.c_[x, y] / 2).astype(int)
    keep = np.r_[True, np.any(np.diff(xy, axis=0) != 0, axis=1)]
    xy, phi = xy[keep], phi[keep]
    piece = (phi / (2 * np.pi * turns_per_trace)).astype(int)
    traces, family = [], []
    for z in range(0, 96, 8):
        for p in range(piece.max() + 1):
            q = xy[piece == p]
            if len(q) >= 6:
                traces.append(np.c_[np.full(len(q), z), q[:, 1], q[:, 0]])
                family.append(0)
    zs = np.arange(0, 90, 2)
    for px, py in xy[::15]:
        traces.append(np.c_[zs, np.full(len(zs), py), np.full(len(zs), px)])
        family.append(1)
    n = np.array([len(t) for t in traces])
    np.concatenate(traces).astype("<i4").tofile(os.path.join(folder, "coordinates.i32"))
    np.r_[0, np.cumsum(n)].astype("<i8").tofile(os.path.join(folder, "offsets.i64"))
    np.array([[t[:, 0].min(), t[:, 0].max()] for t in traces]).astype("<i4").tofile(os.path.join(folder, "z_bounds.i32"))
    np.array(family, np.int8).tofile(os.path.join(folder, "family_codes.i8"))
    json.dump({"track_count": len(traces), "point_count": int(n.sum())}, open(os.path.join(folder, "metadata.json"), "w"))


def read_sense(sense, turns_per_trace, mirror=False, crumple=0.0):
    """what the solver reads: +1, -1, or None when it refuses"""
    with tempfile.TemporaryDirectory() as d:
        write_store(d, sense, turns_per_trace, mirror, crumple)
        axis = os.path.join(d, "axis.json")
        json.dump({"control_points": [{"x": CX, "y": CY, "z": 0}]}, open(axis, "w"))
        with contextlib.redirect_stdout(io.StringIO()):
            try:
                lattice.main([d, axis, "0", "96", os.path.join(d, "out"), "--no-surfaces"])
            except SystemExit as e:
                assert "winding sense" in str(e), e
                return None
        return int(np.load(os.path.join(d, "out", "wind.npz"))["sense"])


class Sense(unittest.TestCase):
    def test_traces_that_go_round(self):
        for sense in (1, -1):
            for crumple in (0, 120, -120):
                with self.subTest(sense=sense, crumple=crumple):
                    self.assertEqual(read_sense(sense, 1.3, crumple=crumple), sense)

    def test_a_mirrored_scroll_reads_the_other_way(self):
        for sense in (1, -1):
            for crumple in (0, 120, -120):
                with self.subTest(sense=sense, crumple=crumple):
                    self.assertEqual(read_sense(sense, 1.3, mirror=True, crumple=crumple), -sense)

    def test_refuses_when_no_trace_goes_round(self):
        for sense in (1, -1):
            for mirror in (False, True):
                for crumple in (0, 120, -120):
                    with self.subTest(sense=sense, mirror=mirror, crumple=crumple):
                        self.assertIsNone(read_sense(sense, 0.6, mirror, crumple))


if __name__ == "__main__":
    unittest.main()
