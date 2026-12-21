"""End-to-end task tests with independently binned synthetic observations."""

from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

import md_rmc
from lattice import unit_vectors
from pdf_model import PairPDF, Spectrum
from rmc_native import find_executable
from structures import ContactEnvelope, Frame, cell_parameters, wrap, xyz_frames
from test_md_rmc import example, reference_histogram


class Tasks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)
        self.model, self.second, self.pdf = example(self.path)

    def run_task(self, task, *options, engine="python", directory="results"):
        out = self.path / directory
        argv = [
            "--task",
            task,
            "--dump",
            str(self.path / "dump.xyz"),
            "--out",
            str(out),
            "--engine",
            engine,
            "--support",
            "12.7",
            "--dr",
            ".02",
        ]
        if task == "fit":
            argv.extend(
                [
                    "--model",
                    str(self.path / "model.xyz"),
                    "--unit",
                    str(self.path / "POSCAR"),
                    "--gr",
                    str(self.path / "obs.dat"),
                    "--moves",
                    "300",
                ]
            )
        with redirect_stdout(StringIO()):
            result = md_rmc.run(md_rmc.parser().parse_args(argv + list(options)))
        self.assertEqual(json.loads((out / "summary.json").read_text()), result)
        return out, result

    def test_stream_average_partials_and_fluctuations(self):
        out, result = self.run_task("simulate", "--rmax", "12")
        self.assertEqual(result["frames_used"], 2)
        self.assertEqual(set(result["input_sha256"]), {"dump"})
        self.assertNotIn("converged", result)
        self.assertFalse((out / "best.xyz").exists())
        table = np.loadtxt(out / "simulation.csv", delimiter=",", skiprows=1)
        assert_array_equal(table[:, :2], np.loadtxt(out / "G_sim.dat"))
        partials = np.loadtxt(out / "partials.csv", delimiter=",", skiprows=1)
        g = []
        for frac in (self.model.frac, self.second):
            hist = reference_histogram(self.pdf, frac)
            shell = self.pdf.shell
            v = self.pdf.volume
            # Each type has four atoms. The like-type rows count each pair once.
            g.append(hist * v / shell / np.array([8, 16, 8])[:, None])
        assert_allclose(partials[:, 1:].T, np.mean(g, axis=0)[:, :600])
        assert_allclose(table[:, 4], partials[:, 1:] @ [0.25, 0.5, 0.25])
        assert_allclose(table[:, 3], partials[:, 1:] @ self.pdf.coefficients)
        curves = [
            self.pdf.curve(reference_histogram(self.pdf, f)) for f in (self.model.frac, self.second)
        ]
        # Only the common radii (0.5, 0.6, ...) are needed for this comparison.
        assert_allclose(table[24::5, 1], np.mean(curves, axis=0)[::2], atol=1e-11)
        assert_allclose(table[24::5, 2], np.std(curves, axis=0)[::2], atol=1e-11)
        self.assertGreater(table[:, 2].max(), 0)
        self.assertTrue(result["mean_histogram_verified"])

    def test_simulation_stride_and_invalid_frames(self):
        out, result = self.run_task("simulate", "--stride", "2")
        self.assertEqual((result["frames"], result["frames_used"]), (2, 1))
        table = np.loadtxt(out / "simulation.csv", delimiter=",", skiprows=1)
        assert_array_equal(table[:, 2], np.zeros(len(table)))
        with self.assertRaises(ValueError):
            self.run_task("simulate", "--rmax", "30", directory="bad")
        with self.assertRaises(ValueError):
            self.run_task("simulate", "--stride", "0", directory="bad")
        path = self.path / "dump.xyz"
        rows = path.read_text().splitlines()
        rows[-1] = rows[-1].replace("S ", "Cu ")
        path.write_text("\n".join(rows))
        with self.assertRaisesRegex(ValueError, "species"):
            self.run_task("simulate", "--stride", "2", directory="invalid")

    def target(self, strain, angles, moved=True):
        cell = unit_vectors(self.model.cell, strain, angles)
        changed = self.pdf.with_cell(cell)
        frac = self.second if moved else self.model.frac
        hist = reference_histogram(changed, frac)
        np.savetxt(self.path / "obs.dat", np.column_stack((changed.obs_r, changed.curve(hist))))
        return cell

    def test_lattice_and_ions_fractional_provenance(self):
        cell = self.target([0.015, -0.015, 0], [0, 0, 0])
        out, report = self.run_task("fit")
        self.assertEqual(report["lattice_mode"], "abc")
        self.assertEqual(list(report["targets_percent"].values()), [2, 4, 5])
        self.assertTrue(report["converged"] and report["hard_constraints_verified"])
        self.assertEqual(report["passed"], {"1-4": True, "1-10": True, "full": True})
        self.assertTrue(report["trajectory_diagnostics_passed"])
        assert_allclose(report["relative_length_change"], [0.015, -0.015, 0])
        self.assertAlmostEqual(report["reference_metric_rms_A"], report["md_frame_rms_range_A"][1])
        self.assertGreater(report["accepted"], 0)
        self.assertGreater(report["best_lattice_round"], 0)
        self.assertLess(report["source_max_error_fractional"], 1e-12)
        assert_allclose(report["supercell_A"], cell)
        assert_allclose(report["refined_cell_parameters"][3:], [90, 90, 90])
        self.assertAlmostEqual(report["number_density_A3"], 8 / np.linalg.det(cell))
        best = next(xyz_frames(out / "best.xyz"))
        assert_allclose(best.frac, self.second, atol=1.0e-12)
        self.assertLess(max(report["rw_percent"].values()), 1.0e-8)
        big = list(xyz_frames(out / "rmc_supercell.xyz"))
        folded = list(xyz_frames(out / "rmc_unitcell.xyz"))
        sources = np.array([self.model.frac, self.second])
        for a, b, row in zip(big, folded, report["snapshots"], strict=True):
            assert_allclose(a.cell, row["supercell_A"])
            assert_allclose(a.cell, np.diag([2, 1, 1]) @ b.cell)
            assert_allclose(b.frac, wrap(a.frac @ [[2, 0, 0], [0, 1, 0], [0, 0, 1]]), atol=1.0e-12)
            err = a.frac - sources
            self.assertTrue((abs(err - np.rint(err)).max(axis=2).min(axis=0) < 1.0e-12).all())
        md = list(xyz_frames(out / "md_unitcell.xyz"))
        assert_allclose(md[-1].cell, np.diag([13.0, 27.0, 28.0]))
        self.assertTrue((out / "lattice.csv").is_file())

    def test_angles_are_opt_in_and_bounded(self):
        cell = self.target([0, 0, 0], [0, 0, 1], moved=False)
        _, locked = self.run_task("fit", "--moves", "0", directory="locked")
        assert_allclose(locked["refined_cell_parameters"][3:], [90, 90, 90])
        _, free = self.run_task("fit", "--moves", "0", "--refine-angles", directory="free")
        self.assertTrue(free["converged"])
        assert_allclose(free["supercell_A"], cell, atol=1.0e-11)
        self.assertEqual(free["lattice_mode"], "abc_angles")
        self.assertEqual(free["attempts"], 0)
        _, fixed = self.run_task("fit", "--moves", "0", "--fixed-cell", directory="fixed")
        self.assertFalse(fixed["converged"])
        self.assertEqual(fixed["lattice_sweeps"], [])
        assert_allclose(fixed["supercell_A"], self.model.cell)
        with self.assertRaises(ValueError):
            self.run_task("fit", "--angle-limit", "nan", directory="bad")

    def test_coupled_angles(self):
        cell = self.target([0, 0, 0], [1, -1, 0], moved=False)
        _, report = self.run_task("fit", "--moves", "0", "--refine-angles")
        self.assertTrue(report["converged"])
        assert_allclose(report["supercell_A"], cell, atol=1e-11)
        assert_allclose(report["angle_change_deg"], [1, -1, 0], atol=1e-11)

    def test_oblique_orientation_and_cell_tiling(self):
        base = np.array([[1.0, 3.0, 1.0], [-2.0, 1.0, 3.0], [1.0, -1.0, 5.0]])
        if np.linalg.det(base) < 0:
            base[2] *= -1
        scaled = unit_vectors(base, [0.01, -0.02, 0.03], [0, 0, 0])
        assert_allclose(scaled, base * np.array([1.01, 0.98, 1.03])[:, None])
        new = unit_vectors(base, [0.01, -0.02, 0.03], [0.5, -0.4, 0.7])
        assert_allclose(cell_parameters(new)[:3], cell_parameters(scaled)[:3])
        assert_allclose(
            np.subtract(cell_parameters(new)[3:], cell_parameters(base)[3:]), [0.5, -0.4, 0.7]
        )
        self.assertGreater(np.linalg.det(new), 0)
        assert_array_equal(self.pdf.tile, [1, 1, 1])
        trial = self.pdf.with_cell(np.diag([25.0, 27.0, 28.0]))
        assert_array_equal(trial.tile, [2, 1, 1])
        assert_array_equal(trial.histogram(self.second), reference_histogram(trial, self.second))
        with self.assertRaisesRegex(ValueError, "self-image"):
            self.pdf.with_cell(np.diag([12.0, 27.0, 28.0]))

    def test_automatic_short_contact_warning(self):
        model = Frame(
            np.eye(3) * 30,
            np.array(["Cu", "S", "Cu", "S"]),
            np.array([[0.1, 0.1, 0.1], [0.18, 0.1, 0.1], [0.6, 0.6, 0.6], [0.7, 0.6, 0.6]]),
        )
        other = model.frac.copy()
        other[[1, 3], 0] = [0.2, 0.68]
        spectrum = Spectrum(np.column_stack((np.arange(1.0, 13.0), np.ones(12))))
        pdf = PairPDF(
            model,
            spectrum,
            dr=0.02,
            support=12.7,
            qmin=0.45,
            qmax=31.5,
            window="lorch",
            qdamp=0.0,
            lengths={},
        )
        contacts = ContactEnvelope(pdf)
        contacts.observe(model.frac)
        contacts.observe(other)
        self.assertFalse(any(row["ranks_outside_md"] for row in contacts.check(other)))
        mixed = model.frac.copy()
        mixed[3] = other[3]
        self.assertTrue(any(row["ranks_outside_md"] for row in contacts.check(mixed)))

    def test_native_simulation_and_joint_fit(self):
        try:
            find_executable()
        except FileNotFoundError:
            self.skipTest("Native RMCProfile unavailable.")
        a, _ = self.run_task("simulate", engine="python", directory="py")
        b, _ = self.run_task("simulate", engine="rmcprofile", directory="native")
        for f in ("simulation.csv", "partials.csv"):
            assert_allclose(
                np.loadtxt(a / f, delimiter=",", skiprows=1),
                np.loadtxt(b / f, delimiter=",", skiprows=1),
                atol=1e-11,
            )
        self.target([0.015, -0.015, 0], [0, 0, 0])
        _, report = self.run_task("fit", engine="rmcprofile")
        self.assertTrue(report["converged"] and report["histogram_verified"])

    def test_numba_matches_explicit_image_sum(self):
        try:
            from fast_pairs import histogram
        except ImportError:
            self.skipTest("Optional numba unavailable.")
        cell = np.array([[17.0, 0.0, 0.0], [5.0, 18.0, 0.0], [-2.0, -3.0, 20.0]])
        pdf = self.pdf.with_cell(cell)
        frac = np.random.default_rng(21).random((8, 3))
        assert_array_equal(histogram(pdf, frac), reference_histogram(pdf, frac))
        with self.assertRaises(ValueError):
            histogram(pdf, np.zeros((8, 3)))


if __name__ == "__main__":
    unittest.main()
