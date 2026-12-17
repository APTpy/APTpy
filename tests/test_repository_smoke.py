"""Synthetic regression checks; no experimental datasets or GUI required."""
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


store = load("project_store_test", "source/project_store.py")
calibration = load("calibration_test", "source/candidate/mass_calibration.py")
overlap = load("overlap_test", "source/isotope/apt_isotope_overlap.py")
reconstruction = load("reconstruction_test", "source/reconstruction/model.py")


class RepositorySmokeTests(unittest.TestCase):
    def test_project_merge_preserves_other_modules_and_rejects_nan(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "project.json"
            store.merge_project(path, {"candidate": [1], "ranges": [2]}, require_new=True)
            store.merge_project(path, {"background": {"level": 3}})
            before = path.read_bytes()
            self.assertEqual(json.loads(before)["ranges"], [2])
            with self.assertRaises(ValueError):
                store.merge_project(path, {"bad": float("nan")})
            self.assertEqual(path.read_bytes(), before)
            with self.assertRaises(FileExistsError):
                store.merge_project(path, {}, require_new=True)

    def test_calibration_changes_only_mass_bytes_and_never_overwrites(self):
        with tempfile.TemporaryDirectory() as folder:
            source = Path(folder) / "raw.epos"
            target = Path(folder) / "calibrated.epos"
            values = np.arange(33, dtype=">f4").reshape(3, 11)
            values[:, 3] = [12, 28, 56]
            values.tofile(source)
            original = source.read_bytes()
            fit = {"slope": 1.0001, "intercept": .01}
            calibration.calibrated_copy(source, target, fit, chunk_records=1)
            changed = target.read_bytes()
            for offset in range(0, len(original), 44):
                self.assertEqual(original[offset:offset+12], changed[offset:offset+12])
                self.assertEqual(original[offset+16:offset+44], changed[offset+16:offset+44])
            np.testing.assert_allclose(
                np.frombuffer(changed, dtype=">f4").reshape(-1, 11)[:, 3],
                values[:, 3].astype(float)*fit["slope"]+fit["intercept"], rtol=1e-6)
            self.assertEqual(source.read_bytes(), original)
            with self.assertRaises(FileExistsError):
                calibration.calibrated_copy(source, target, fit)

    def test_exact_half_open_epos_counts_and_xyz(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "events.epos"
            values = np.zeros((5, 11), dtype=">f4")
            values[:, :3] = np.arange(15).reshape(5, 3)
            values[:, 3] = [.5, 1, 1.5, 2, 3]
            values.tofile(path)
            model = {"ranges": [{"lower_mz": 1., "upper_mz": 2.},
                                {"lower_mz": 2., "upper_mz": 3.}]}
            counts, label = overlap.count_ranges(model, epos_path=path, chunk_size=2)
            np.testing.assert_array_equal(counts, [2, 1])
            np.testing.assert_array_equal(reconstruction.open_epos(path)[:, :3], values[:, :3])
            self.assertIn("exact", label)

    def test_fractional_background_edges_and_poisson_fit(self):
        project = {
            "spectrum_cache": {"mass": [1., 2., 3.], "bin_width": 1.},
            "background_analysis": {"parameters": {"level": 10},
                                    "background_counts": [10., 10., 10.]},
        }
        model = {"ranges": [{"id": "r1", "lower_mz": 1., "upper_mz": 2.}]}
        background, components = overlap.background_for_ranges(project, model)
        np.testing.assert_allclose(background, [10.])
        self.assertAlmostEqual(components[0]["general"], 10.)
        A = np.array([[.8, .1], [.2, .9]])
        expected = np.array([100., 200.])
        fixed = np.array([5., 5.])
        totals, fitted = overlap.poisson_fit(A, A @ expected + fixed, fixed)
        np.testing.assert_allclose(totals, expected, rtol=1e-4)
        np.testing.assert_allclose(fitted, A @ expected + fixed, rtol=1e-4)


if __name__ == "__main__":
    unittest.main()
