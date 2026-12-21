"""Regression tests for fully automatic fit decisions and physical screening."""

import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import md_rmc
from adaptive import interval_weights, local_direction, propose
from guards import TrajectoryBounds, pairs_within
from lattice import LatticeSearch, balanced_rank
from nep_guard import PotentialGuard
from pdf_model import Spectrum
from structures import ContactEnvelope, Snapshot, site_mapping, read_poscar
from test_md_rmc import example, reference_histogram


class AutomaticFit(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.model, self.target, self.pdf = example(self.root)
        self.frames = np.array([self.model.frac, self.target])
        unit = read_poscar(self.root / "POSCAR")
        self.mapping = site_mapping(self.model, unit, np.diag([2, 1, 1]))
        self.bounds = self.learn(self.frames)

    def learn(self, frames):
        bounds = TrajectoryBounds(self.model, self.pdf, self.mapping)
        contacts = ContactEnvelope(self.pdf)
        for x in frames:
            bounds.observe(x)
            contacts.observe(x)
        bounds.prepare(contacts)
        return bounds

    def run_fit(self, folder, *options):
        args = md_rmc.parser().parse_args(
            [
                "--engine",
                "python",
                "--out",
                folder,
                "--dr",
                ".02",
                "--support",
                "12.7",
                "--moves",
                "100",
                *options,
            ]
        )
        for key in ("unit", "dump", "model", "out", "gr"):
            setattr(args, key, self.root / getattr(args, key))
        return md_rmc.run(args)

    def test_adaptation_is_reproducible_and_rejections_accounted_for(self):
        first = self.run_fit("first", "--fixed-cell")
        second = self.run_fit("second", "--fixed-cell")
        self.assertTrue(first["converged"])
        self.assertEqual(first, second)
        self.assertEqual(first["stop_reason"], "converged")
        log = (self.root / "first/decisions.jsonl").read_text()
        self.assertEqual(log, (self.root / "second/decisions.jsonl").read_text())
        decisions = [json.loads(row) for row in log.splitlines()]
        self.assertEqual(decisions[-1]["reason"], "converged")
        ions = [s for s in decisions if s["event"] == "ions"]
        self.assertEqual(len(ions), first["attempts"])
        self.assertEqual(sum(s["accepted"] for s in ions), first["accepted"])
        self.assertEqual(first["attempts"], first["accepted"] + sum(first["rejections"].values()))
        self.assertEqual(first["physical_bounds"]["pair_excess_bins"], 0)
        self.assertFalse(first["potential_screened"])
        self.assertEqual(
            self.run_fit("legacy", "--fixed-cell", "--strategy", "classic")["strategy"], "classic"
        )

    def test_stall_restarts_and_never_claims_success(self):
        lines = (self.root / "dump.xyz").read_text().splitlines(keepends=True)
        (self.root / "dump.xyz").write_text("".join(lines[:10]) * 2)
        result = self.run_fit("blocked", "--fixed-cell", "--patience", "4")
        self.assertEqual(result["stop_reason"], "stalled")
        self.assertFalse(result["converged"])
        self.assertEqual(result["restarts"], 2)
        self.assertEqual(result["attempts"], 12)
        self.assertEqual(result["rejections"], {"no_change": 12})
        self.assertEqual(
            self.run_fit("short", "--fixed-cell", "--moves", "2")["stop_reason"], "budget_exhausted"
        )
        with self.assertRaisesRegex(ValueError, "patience"):
            self.run_fit("bad", "--patience", "0")

    def test_balanced_score_keeps_all_three_ranges_active(self):
        targets = np.array([2.0, 4.0, 5.0])
        before = np.array([23.0, 32.0, 38.0])
        after = np.array([21.5, 33.0, 54.0])
        self.assertLess(max(after / targets), max(before / targets))
        self.assertLess(balanced_rank(before, targets), balanced_rank(after, targets))
        self.assertLess(
            balanced_rank(targets, targets), balanced_rank(np.array([0.0, 0.0, 5.00001]), targets)
        )

    def test_partial_rollback_keeps_legal_samples(self):
        current = self.frames[0]
        trial = self.target.copy()
        trial[1] += np.array([0.0, 0.04, 0.0])
        undo = self.bounds.balance(current, trial, np.array([0, 1]))
        np.testing.assert_array_equal(undo, [1])
        trial[undo] = current[undo]
        self.assertIsNone(self.bounds.violation(trial))
        np.testing.assert_array_equal(trial, self.target)

    def test_incomplete_contact_data_is_not_accepted(self):
        with self.assertRaisesRegex(ValueError, "finite MD contact"):
            self.bounds.prepare(ContactEnvelope(self.pdf))

    def test_logged_sources_reconstruct_winning_configuration(self):
        result = self.run_fit("replay", "--fixed-cell")
        rows = [
            json.loads(row)
            for row in (self.root / "replay/decisions.jsonl").read_text().splitlines()
        ]
        sources = np.full(self.pdf.n, rows[0]["initial_frame"] - 1)
        for row in rows:
            if row["event"] == "ions" and row["accepted"]:
                sources[np.array(row["atom_rows"]) - 1] = np.array(row["source_frames"]) - 1
        np.testing.assert_array_equal(
            sources + 1, np.loadtxt(self.root / "replay/best.xyz", skiprows=2, usecols=5)
        )
        self.assertTrue(result["converged"])

    def test_site_rms_and_coordination_guards(self):
        x = self.model.frac.copy()
        x[1] += self.target[0] - self.model.frac[0]
        self.assertTrue(self.bounds.violation(x).startswith("rms_site_"))
        for f in self.frames:
            self.assertIsNone(self.bounds.violation(f))
        # The same number of close contacts cannot be shifted arbitrarily
        # between the first and second coordination shells.
        cdf = self.bounds.cdf(self.target)
        ij = np.unravel_index(cdf.argmax(), cdf.shape)
        self.bounds.shells = [ij]
        self.bounds.low[ij] = cdf[ij] + 1
        self.assertEqual(self.bounds.violation(self.target), "coordination")

    def test_oblique_short_pairs_match_integer_images(self):
        cell = np.array([[8.0, 0.0, 0.0], [2.0, 7.0, 0.0], [1.0, 2.0, 9.0]])
        x = np.random.default_rng(3).random((40, 3))
        i, j, _, d = pairs_within(x, cell, 2.5)
        offsets = np.array(list(np.ndindex(3, 3, 3))) - 1
        dist = np.linalg.norm(
            (x[:, None, None, :] - x[None, :, None, :] + offsets) @ cell, axis=3
        ).min(2)
        np.testing.assert_allclose(sorted(d), sorted(dist[np.triu(dist < 2.5, 1)]))
        np.testing.assert_allclose(d, dist[i, j])

    def test_feedback_and_local_projection(self):
        w = interval_weights(np.array([2.0, 4.0, 25.0]), np.array([2.0, 4.0, 5.0]))
        self.assertGreater(w[2], w[0])
        self.assertAlmostEqual(w.sum(), 1.0)
        h = self.pdf.histogram(self.frames[0])
        curve = self.pdf.curve(h)
        s = Spectrum(np.column_stack((self.pdf.obs_r, curve + 0.02)))
        v = local_direction(self.pdf, s, self.frames[0], curve, w)
        np.testing.assert_allclose(v.sum(axis=0), np.zeros(3), atol=1.0e-10)
        self.assertTrue(np.isfinite(v).all())

    def test_guided_block_uses_intact_vectors_across_a_periodic_face(self):
        n = self.pdf.n
        x = self.frames[0]
        # The target alternates two different source frames. The first atom
        # crosses a periodic face, so a direct Cartesian subtraction would fail.
        shift = np.array([-0.0192, 0.0081, -0.001])
        frames = np.stack([x, (x + shift) % 1, (x - shift) % 1])
        desired = np.where(np.arange(n) % 2 == 0, 1, 2)
        direction = np.where((desired == 1)[:, None], shift, -shift) @ self.model.cell
        state = Snapshot(0, np.zeros(n, dtype=int), np.ones(3), self.model.cell, 0)
        actual = propose(frames, state, x, self.pdf, np.random.default_rng(11), n, 1.0, direction)
        np.testing.assert_array_equal(actual, desired)
        np.testing.assert_array_equal(state.source, np.zeros(n))

    def test_converged_trial_cannot_override_potential_veto(self):
        fake = self.root / "fake_model"
        fake.write_text("test")
        # Force the potential check to reject the otherwise exact solution.
        original = PotentialGuard.check

        def veto(guard, frac, cell):
            report = original(guard, frac, cell)
            if np.allclose(frac, self.target):
                report["rejection"] = "nep_force"
            return report

        with (
            patch("md_rmc.calculator", return_value=lambda f, c: (0.0, 1.0)),
            patch.object(PotentialGuard, "check", new=veto),
        ):
            result = self.run_fit("veto", "--nep", str(fake), "--fixed-cell")
        self.assertFalse(result["converged"])
        self.assertGreater(result["rejections"]["nep_force"], 0)
        self.assertEqual(result["accepted"], 0)

    def test_matched_potential_rejects_mixed_ions_and_invalid_results(self):
        def fake(f, cell):
            return np.linalg.det(cell) / 1000.0, float(np.linalg.norm(f - self.frames[0]))

        guard = PotentialGuard(fake, self.frames, 0)
        larger = self.model.cell * 1.02
        self.assertIsNone(guard.check(self.frames[1], larger)["rejection"])
        x = self.frames[1].copy()
        x[2, 1] += 0.2
        self.assertEqual(guard.check(x, self.model.cell)["rejection"], "nep_force")
        self.assertEqual(len(guard.references), 2)
        guard.evaluate = lambda f, c: (float("nan"), 1.0)
        with self.assertRaises(ArithmeticError):
            guard.check(x, self.model.cell)
        with self.assertRaisesRegex(ValueError, "requires"):
            self.run_fit("bad", "--strategy", "classic", "--nep", "missing")

    def test_nep_option_records_verified_frames(self):
        fake = self.root / "fake_model"
        fake.write_text("test")
        with patch("md_rmc.calculator", return_value=lambda f, c: (0.0, 1.0)):
            result = self.run_fit("with_nep", "--nep", str(fake), "--fixed-cell")
        self.assertTrue(result["converged"] and result["potential_screened"])
        self.assertEqual(result["potential_check"]["frames"], [1, 2])
        self.assertEqual(result["input_sha256"]["nep"], md_rmc.digest(fake))

    def test_lattice_trials_record_and_cannot_bypass_physical_checks(self):
        f = self.frames[0]

        def count(pdf, frac, stage):
            return pdf.histogram(frac)

        def veto(frac, cell):
            return {"rejection": "nep_force"}

        h = self.pdf.histogram(f)
        p = self.pdf.with_cell(self.model.cell * 1.015)
        s = Spectrum(np.column_stack((p.obs_r, p.curve(reference_histogram(p, f)))))
        search = LatticeSearch(self.model.cell, np.eye(3), 1, 0.03, 0.0, count)
        start = s.rw(self.pdf.curve(h))
        with patch.object(PotentialGuard, "check", side_effect=veto):
            result = search.sweep(
                self.pdf,
                s,
                f,
                h,
                start,
                0,
                prefer_rank=True,
                potential=PotentialGuard(None, self.frames, 0),
            )
        np.testing.assert_array_equal(result[2], start)
        self.assertTrue(any(row["potential"] for row in search.log[0]["trials"]))
        self.assertFalse(any(row["accepted"] for row in search.log[0]["trials"]))


if __name__ == "__main__":
    unittest.main()
