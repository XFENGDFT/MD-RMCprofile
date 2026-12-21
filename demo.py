"""Build an eight-atom example and check both command-line tasks end to end."""

import argparse
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from pdf_model import PairPDF, Spectrum
from structures import Frame, read_poscar, wrap, write_xyz, xyz_frames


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


def example(folder, strain=(0.0, 0.0, 0.0)):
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
    target_pdf = pdf.with_cell(model.cell * (1 + np.asarray(strain))[:, None])
    target = target_pdf.curve(reference_histogram(target_pdf, second))
    np.savetxt(folder / "G.dat", np.column_stack((r, target, 0.1 + 0.01 * r)))
    return model, second, pdf


def run_example(folder, engine="python", executable=None):
    """Recover the known cell and the atom that crosses a periodic face."""
    if any(folder.iterdir()):
        raise FileExistsError(f"Demo requires an empty directory: {folder}")
    strain = [0.015, -0.015, 0.0]
    _, expected, _ = example(folder, strain)
    script = Path(__file__).resolve().with_name("md_rmc.py")
    base = [sys.executable, str(script), "--engine", engine, "--dr", "0.02", "--support", "12.7"]
    if executable:
        base.extend(["--rmcprofile", str(executable.resolve())])
    subprocess.run(base + ["--task", "simulate", "--rmax", "12"], cwd=folder, check=True)
    subprocess.run(base + ["--task", "fit", "--moves", "300"], cwd=folder, check=True)

    sim = json.loads((folder / "simulation/summary.json").read_text(encoding="utf-8"))
    fit = json.loads((folder / "fit/summary.json").read_text(encoding="utf-8"))
    if sim["frames_used"] != 2 or not fit["converged"] or not fit["hard_constraints_verified"]:
        raise RuntimeError("Simulation or refinement failed its acceptance checks.")
    np.testing.assert_allclose(fit["relative_length_change"], strain, rtol=0, atol=1e-10)
    best = next(xyz_frames(folder / "fit/best.xyz"))
    np.testing.assert_allclose(best.frac, expected, rtol=0, atol=1e-10)
    print(f"PASS ({engine}): two MD frames, joint refinement and fractional coordinates.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    storage = p.add_mutually_exclusive_group()
    storage.add_argument("--check", action="store_true", help="Use temporary data only")
    storage.add_argument("--out", type=Path, help="New or empty demo directory")
    p.add_argument("--engine", choices=["python", "numba", "rmcprofile"], default="python")
    p.add_argument("--rmcprofile", type=Path)
    args = p.parse_args()
    try:
        if args.check:
            with tempfile.TemporaryDirectory(prefix="mdrmc_") as tmp:
                run_example(Path(tmp), args.engine, args.rmcprofile)
        else:
            folder = args.out or Path(tempfile.mkdtemp(prefix="mdrmc_demo_", dir=Path.cwd()))
            folder.mkdir(parents=True, exist_ok=True)
            print(f"Synthetic example: {folder.resolve()}", flush=True)
            run_example(folder, args.engine, args.rmcprofile)
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
