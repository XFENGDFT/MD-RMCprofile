"""Numerical tests and a self-contained synthetic MD-to-PDF refinement."""

from itertools import combinations, product
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.integrate import quad

import md_rmc
from pdf_model import FourierWindow, PairPDF, Spectrum, read_spectrum
from rmc_native import find_executable, native_histogram
from structures import (
    Frame,
    align_frame,
    contact_limits,
    periodic_rms,
    read_model,
    read_poscar,
    site_mapping,
    wrap,
    write_xyz,
    xyz_frames,
)


def reference_histogram(pdf, frac):
    """Brute force integer translations, with no minimum-image convention."""
    result = np.zeros((len(pdf.pair_weights), pdf.size), dtype=int)
    for i, j in combinations(range(len(frac)), 2):
        pair = pdf.pair_index[pdf.types[i], pdf.types[j]]
        for translation in product(range(-1, 2), repeat=3):
            vector = (frac[i] - frac[j] + translation) @ pdf.cell
            index = int(np.linalg.norm(vector) / pdf.dr + 0.5) - 1
            if 0 <= index < pdf.size:
                result[pair, index] += 1
    return result


def example(folder):
    """Only one atom needs to move to generate the target curve."""
    (folder / "POSCAR").write_text(
        "toy\n1.0\n13 0 0\n0 27 0\n0 0 28\nCu S\n2 2\nSelective dynamics\nDirect\n"
        "0.01 0.23 0.32 T T T\n0.48 0.25 0.4 T T T\n"
        "0.82 0.26 0.31 T T T\n0.47 0.35 0.35 T T T\n",
        encoding="ascii",
    )
    unit = read_poscar(folder / "POSCAR")
    first = np.concatenate([unit.frac, unit.frac + [1, 0, 0]]) / [2, 1, 1]
    second = first.copy()
    second[0] = wrap(first[0] + [-0.0192, 0.0081, -0.001])
    model = Frame(np.diag([26.0, 27.0, 28.0]), np.tile(unit.species, 2), first)
    with (folder / "model.xyz").open("w") as out:
        write_xyz(out, model.cell, first, model, np.zeros(8, int), "Time=0")
    with (folder / "dump.xyz").open("w") as out:
        for t, frame in enumerate((first, second)):
            write_xyz(out, model.cell, frame, model, np.full(8, t), f"Time={t}")
    r = np.arange(0.5, 12.01, 0.05)
    spectrum = Spectrum(np.column_stack((r, np.ones_like(r))))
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
    target = pdf.curve(reference_histogram(pdf, second))
    np.savetxt(folder / "G.dat", np.column_stack((r, target, 0.1 + 0.01 * r)))
    return model, second, pdf


class TestPhysics(unittest.TestCase):
    def test_window_against_direct_quadrature(self):
        r = np.arange(1, 31) * 0.05
        raw = np.cos(3 * r) - 1.3 * r
        for window in ("lorch", "box"):
            curve = FourierWindow(len(r), 0.05, 0.37, 21.0, window).apply(raw)
            for index in (0, 7, 17, 29):

                def integral(q):
                    m = np.sinc(q / 21.0) if window == "lorch" else 1.0
                    return 0.05 * 2 / np.pi * np.sin(q * r[index]) * m * (np.sin(q * r) @ raw)

                exact = quad(integral, 0.37, 21.0, epsabs=1e-12)[0]
                self.assertAlmostEqual(curve[index], exact, places=11)

    def test_rw_ranges_endpoints_sigma_and_inclusive_limits(self):
        data = np.array(
            [
                [0.0, -3.0, 2.0],
                [1.0, 1.0, 1.0],
                [4.0, 2.0, 2.0],
                [10.0, -1.0, 1.0],
                [11.0, 2.0, 1.0],
            ]
        )
        curve = data[:, 1] + [2, 0, 1, 2, 0]
        s = Spectrum(data)
        assert_allclose(s.rw(curve), 100 * np.sqrt([1 / 5, 5 / 6, 9 / 19]))
        weighted = Spectrum(data, use_sigma=True)
        assert_allclose(weighted.rw(curve), 100 * np.sqrt([0.25 / 2, 4.25 / 3, 5.25 / 9.25]))
        assert_array_equal(s.targets, [2, 4, 5])
        self.assertTrue(s.converged([2, 4, 5]))
        for index in range(3):
            rw = s.targets.copy()
            rw[index] = np.nextafter(rw[index], np.inf)
            self.assertFalse(s.converged(rw))
        self.assertTrue(s.converged([1.999, 3.999, 4.999]))
        with self.assertRaises(ValueError):
            Spectrum(np.zeros((0, 2)))
        with self.assertRaises(ValueError):
            Spectrum(np.column_stack((np.arange(2, 15), np.ones(13))))
        with self.assertRaises(ValueError):
            Spectrum(data[::-1])

    def test_skew_periodic_images_and_increment(self):
        rng = np.random.default_rng(21)
        cell = np.array([[18.0, 0, 0], [8.0, 21.0, 0], [-3.0, 4.0, 25.0]])
        model = Frame(cell, np.array(["H", "Cu", "S"] * 4), rng.random((12, 3)))
        first, second = model.frac[:6], model.frac[6:]
        images = np.array(list(product((-1, 0, 1), repeat=3)))
        nearest = np.linalg.norm((first - second + images[:, None, :]) @ cell, axis=2).min(axis=0)
        self.assertAlmostEqual(periodic_rms(first, second, cell), np.sqrt(np.mean(nearest**2)))
        spectrum = Spectrum(np.column_stack((np.arange(13), np.ones(13))))
        pdf = PairPDF(
            model,
            spectrum,
            dr=0.025,
            support=14.0,
            qmin=0,
            qmax=20,
            window="box",
            qdamp=0.03,
            lengths={},
        )
        self.assertAlmostEqual(pdf.coefficients.sum(), 1.0)
        self.assertTrue((pdf.pair_weights < 0).any())
        frac = model.frac.copy()
        hist = pdf.histogram(frac)
        assert_array_equal(hist, reference_histogram(pdf, frac))
        for _ in range(10):
            i = rng.integers(pdf.n)
            position = rng.random(3)
            change = pdf.change(frac, i, position, np.zeros((3, 3)))
            before = pdf.curve(hist)
            frac[i] = position
            hist += change
            assert_array_equal(hist, reference_histogram(pdf, frac))
            assert_allclose(before + pdf.curve(change, delta=True), pdf.curve(hist), atol=2e-12)
        with self.assertRaisesRegex(ValueError, "self-image"):
            PairPDF(
                model,
                spectrum,
                dr=0.02,
                support=19.0,
                qmin=0,
                qmax=20,
                window="box",
                qdamp=0,
                lengths={},
            )

    def test_shell_and_baseline(self):
        model = Frame(np.eye(3) * 30, np.array(["Cu", "S"]), np.array([[0.0, 0, 0], [0.1, 0, 0]]))
        spectrum = Spectrum(np.column_stack((np.arange(1.0, 12.0), np.ones(11))))
        pdf = PairPDF(
            model,
            spectrum,
            dr=0.05,
            support=12.0,
            qmin=0.0,
            qmax=20.0,
            window="box",
            qdamp=0.0,
            lengths={"Cu": 2.0, "S": 4.0},
        )
        hist = pdf.histogram(model.frac)
        self.assertEqual(hist.sum(), 1)
        self.assertEqual(hist[1, 59], 1)
        shell = 4 * np.pi / 3 * ((3 + 0.025) ** 3 - (3 - 0.025) ** 3)
        raw = -4 * np.pi * (2 / 30**3) * pdf.r
        raw[59] += 4 * np.pi * 3 * (2 * 2 * 4) / (2 * 3**2 * shell)
        assert_allclose(pdf.curve(hist), pdf.filter.apply(raw)[19:220:20], atol=1e-12)

    def test_identity_and_contact_rejection(self):
        model = Frame(
            np.eye(3) * 26.0,
            np.array(["Cu", "S", "Cu"]),
            np.array([[0.96, 0.1, 0.1], [0.04, 0.1, 0.1], [0.4, 0.1, 0.1]]),
            np.array([5, 2, 9]),
        )
        reordered = Frame(model.cell, model.species[::-1], model.frac[::-1], model.ids[::-1])
        assert_array_equal(align_frame(reordered, model), model.frac)
        limits = contact_limits(model.frac, model.cell, np.array([0, 1, 0]))
        self.assertAlmostEqual(limits[0, 1], 2.08)
        s = Spectrum(np.column_stack((np.arange(12), np.ones(12))))
        pdf = PairPDF(
            model,
            s,
            dr=0.02,
            support=12.0,
            qmin=0.0,
            qmax=20.0,
            window="box",
            qdamp=0.0,
            lengths={},
        )
        self.assertIsNone(pdf.change(model.frac, 0, [0.02, 0.1, 0.1], limits))
        with self.assertRaisesRegex(ValueError, "IDs"):
            align_frame(Frame(model.cell, model.species, model.frac, np.array([1, 2, 9])), model)


class TestWorkflow(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.folder = Path(scratch.name)
        self.model, self.target, self.pdf = example(self.folder)

    def arguments(self, engine="python"):
        args = md_rmc.parser().parse_args(
            [
                "--engine",
                engine,
                "--fixed-cell",
                "--out",
                "fit",
                "--dr",
                ".02",
                "--support",
                "12.7",
                "--moves",
                "100",
                "--save-every",
                "3",
            ]
        )
        for name in ("model", "dump", "unit", "gr", "out"):
            setattr(args, name, self.folder / getattr(args, name))
        return args

    def test_end_to_end(self):
        args = self.arguments()
        result = md_rmc.run(args)
        self.assertTrue(result["converged"])
        self.assertGreater(result["attempts"], 0)
        self.assertLess(max(result["rw_percent"].values()), 1e-8)
        best = next(xyz_frames(args.out / "best.xyz"))
        assert_allclose(best.frac, self.target, atol=1e-12)
        original = list(xyz_frames(args.dump))
        md = list(xyz_frames(args.out / "md_unitcell.xyz"))
        self.assertEqual(len(md), len(original))
        for raw, folded in zip(original, md):
            assert_allclose(folded.frac, wrap(raw.frac * [2, 1, 1]), atol=1e-12)
        large = list(xyz_frames(args.out / "rmc_supercell.xyz"))
        small = list(xyz_frames(args.out / "rmc_unitcell.xyz"))
        self.assertEqual(len(large), len(result["snapshots"]))
        for a, b in zip(large, small, strict=True):
            assert_allclose(b.frac, wrap(a.frac * [2, 1, 1]), atol=1e-12)
            valid = [np.max(abs(a.frac - m.frac), axis=1) < 1e-12 for m in original]
            self.assertTrue(np.any(valid, axis=0).all())
        cloud = (args.out / "unitcell_accumulated_atoms.cif").read_text().splitlines()[-8:]
        self.assertAlmostEqual(sum(float(row.split()[-1]) for row in cloud), 4.0)
        pooled = (args.out / "rmc_accumulated.cif").read_text().splitlines()[-8 * len(large) :]
        self.assertAlmostEqual(sum(float(row.split()[-1]) for row in pooled), 4.0)
        self.assertIn("Supercell dimensions: 2 1 1", (args.out / "best.rmc6f").read_text())
        with self.assertRaises(FileExistsError):
            md_rmc.run(args)

    def test_mixed_frame_target(self):
        rng = np.random.default_rng(9786)
        start = self.model.frac
        frames = np.stack(
            [start] + [wrap(start + rng.normal(0.0, 0.004, start.shape)) for _ in range(2)]
        )
        target = frames[[1, 2, 2, 1, 0, 0, 0, 0], np.arange(8)]
        pdf = self.pdf
        limits = np.min([contact_limits(f, pdf.cell, pdf.types) for f in frames], axis=0)
        curve = pdf.curve(reference_histogram(pdf, target))
        spectrum = Spectrum(np.column_stack((pdf.obs_r, curve)))
        for seed in (0, 2, 42):
            best, hist, history, stats = md_rmc.optimize(
                pdf, spectrum, frames, limits, 0, pdf.histogram(start), 1000, seed, 500
            )
            self.assertTrue(spectrum.converged(best.rw))
            self.assertGreater(stats["contact_rejections"], 0)
            self.assertGreater(stats["accepted"], 1)
            self.assertIn(best.step, [h.step for h in history])
            assert_array_equal(hist, reference_histogram(pdf, best.positions(frames)))
            config = best.positions(frames)
            assert_array_equal(config, target)
            self.assertTrue(np.all(contact_limits(config, pdf.cell, pdf.types) >= limits - 1e-9))

    def test_nondiagonal_supercell(self):
        args = self.arguments()
        unit = read_poscar(args.unit)
        matrix = np.array([[2, 1, 0], [0, 1, 0], [0, 0, 1]])
        scaled = np.concatenate((unit.frac, unit.frac + [1, 0, 0]))
        coords = wrap(scaled @ np.linalg.inv(matrix))
        with args.model.open("w") as stream:
            write_xyz(stream, matrix @ unit.cell, coords, self.model, np.zeros(8, int), "Time=0")
        model, transform = read_model(args.model, unit)
        assert_array_equal(transform, matrix)
        assert_allclose(wrap(model.frac @ transform), wrap(scaled), atol=1e-12)
        self.assertIsNone(site_mapping(model, unit, transform))

    def test_nonconvergence(self):
        args = self.arguments()
        args.moves = 0
        result = md_rmc.run(args)
        self.assertFalse(result["converged"])
        self.assertEqual(result["attempts"], 0)
        recorded = json.loads((args.out / "summary.json").read_text())
        self.assertFalse(recorded["converged"])
        saved = np.loadtxt(args.out / "fit.csv", delimiter=",", skiprows=1)
        assert_array_equal(saved[:, [0, 1, 4]], np.loadtxt(args.gr))

    def test_bad_inputs(self):
        args = self.arguments()
        unit = read_poscar(args.unit)
        unit.cell[0, 0] *= 1.2
        with self.assertRaisesRegex(ValueError, "integer supercell"):
            read_model(args.model, unit)
        with self.assertRaisesRegex(ValueError, "repeats"):
            read_model(args.model, read_poscar(args.unit), [1, 1, 1])
        data = args.dump.read_text()
        args.dump.write_text(data.replace("Cu ", "S ", 1))
        with self.assertRaisesRegex(ValueError, "species"):
            md_rmc.run(args)
        args.dump.write_text(data.replace("T T T", "F T T", 1))
        with self.assertRaisesRegex(ValueError, "periodic"):
            md_rmc.run(args)
        args.dump.write_text(data.replace("26 0 0", "25 0 0", 1))
        with self.assertRaisesRegex(ValueError, "Changing MD cell"):
            md_rmc.run(args)
        args.dump.write_text("\n".join(data.splitlines()[:-1]))
        with self.assertRaisesRegex(ValueError, "fields"):
            md_rmc.run(args)

    def test_scaling_and_plain_xyz(self):
        args = self.arguments()
        args.unit.write_text("toy\n-8000\n2 0 0\n0 2 0\n0 0 2\nCu\n1\nCartesian\n1 0 0\n")
        unit = read_poscar(args.unit)
        assert_allclose(unit.cell, np.diag([20.0, 20.0, 20.0]))
        assert_allclose(unit.frac, [[0.5, 0, 0]])
        args.model.write_text("2\nplain\nCu 10 0 0\nCu 30 0 0\n")
        _, matrix = read_model(args.model, unit, [2, 1, 1])
        assert_array_equal(matrix, np.diag([2, 1, 1]))
        with self.assertRaisesRegex(ValueError, "Lattice"):
            read_model(args.model, unit)
        args.gr.write_text("3\nheader\n1 2\n4 1\n10 3\n")
        self.assertEqual(read_spectrum(args.gr, [3, 4, 5], False).points, [2, 3, 3])

    def test_native_refinement_and_tiling(self):
        try:
            exe = find_executable()
        except FileNotFoundError:
            self.skipTest("Set RMCPROFILE_DIR to include the native integration test.")
        args = self.arguments("rmcprofile")
        self.assertTrue(md_rmc.run(args)["converged"])
        exp = read_spectrum(args.gr, args.targets, False)
        pdf = PairPDF(
            self.model,
            exp,
            dr=0.02,
            support=15.0,
            qmin=0.0,
            qmax=20.0,
            window="box",
            qdamp=0.0,
            lengths={},
        )
        hist = native_histogram(pdf, exp, self.target, exe, self.folder / "tile.log")
        assert_array_equal(hist, reference_histogram(pdf, self.target))
        skew = Frame(
            np.array([[18.0, 0, 0], [8.0, 21.0, 0], [-3.0, 4.0, 25.0]]),
            np.array(["Cu", "S", "Bi"] * 5),
            np.random.default_rng(927).random((15, 3)),
        )
        pdf = PairPDF(
            skew,
            exp,
            dr=0.01,
            support=14.0,
            qmin=0.0,
            qmax=20.0,
            window="box",
            qdamp=0.0,
            lengths={},
        )
        hist = native_histogram(pdf, exp, skew.frac, exe, self.folder / "skew.log")
        assert_array_equal(hist, reference_histogram(pdf, skew.frac))


if __name__ == "__main__":
    unittest.main()
