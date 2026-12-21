"""Simulate a trajectory PDF or refine lattice parameters and MD-constrained ions."""

import argparse
from contextlib import contextmanager
import hashlib
import json
import mmap
from pathlib import Path
import tempfile

import numpy as np

import simulation
from adaptive import optimize_auto
from guards import TrajectoryBounds
from lattice import LatticeSearch, objective, rank
from nep_guard import PotentialGuard, calculator
from pdf_model import DEFAULT_TARGETS, PairPDF, read_spectrum
from rmc_native import find_executable, native_histogram, write_rmc6f
from structures import (
    ContactEnvelope,
    Snapshot,
    align_frame,
    cell_parameters,
    contact_limits,
    periodic_rms,
    read_model,
    read_poscar,
    site_mapping,
    wrap,
    write_cloud,
    write_xyz,
    xyz_frames,
)


@contextmanager
def trajectory(path, model, pdf, bounds=None):
    """Cache one pass over XYZ on disk. Retain the multiplicity of all MD samples."""
    contacts = ContactEnvelope(pdf)
    rms = []
    times = []
    with tempfile.TemporaryFile() as cache:
        for index, frame in enumerate(xyz_frames(path, model.cell)):
            frac = align_frame(frame, model)
            contacts.observe(frac)
            if contacts.limits.min() < pdf.dr / 2:
                raise ValueError(
                    f"Overlapping atoms or unresolved distance in MD frame {index + 1}."
                )
            rms.append(bounds.observe(frac) if bounds else periodic_rms(frac, model.frac, pdf.cell))
            time = float(frame.time) if frame.time is not None else None
            if time is not None and not np.isfinite(time):
                raise ValueError("Nonfinite MD time.")
            times.append(time)
            cache.write(frac.tobytes())
        if len(rms) < 2:
            raise ValueError("dump.xyz must contain at least two complete MD frames.")
        if bounds:
            bounds.prepare(contacts)
        cache.flush()
        with mmap.mmap(cache.fileno(), 0, access=mmap.ACCESS_READ) as buffer:
            frames = np.ndarray((len(rms), pdf.n, 3), dtype=np.float64, buffer=buffer)
            yield frames, contacts, times, rms


def optimize(pdf, spectrum, frames, limits, start, hist, moves, seed, save_every, lattice=None):
    """Metropolis annealing on atom/frame indices. All proposals stay on MD support."""
    rng = np.random.default_rng(seed)
    frac = frames[start].copy()
    source = np.full(pdf.n, start, dtype=np.int64)
    reference_cell = pdf.cell
    rounds = lattice.rounds if lattice else 0
    schedule = np.linspace(0, moves, rounds, dtype=int)
    lattice_round = step = 0
    curve = pdf.curve(hist)
    rw = spectrum.rw(curve)

    def snapshot():
        return Snapshot(step, source.copy(), rw, pdf.cell, lattice_round)

    energy = objective(rw, spectrum.targets)
    temperature = max(energy, 1.0) / pdf.n
    best = snapshot()
    best_hist = hist.copy()
    history = [best]
    accepted = rejected = 0
    print("Initial Rw (%)", rw, flush=True)
    while not spectrum.converged(rw):
        if lattice_round < rounds and step == schedule[lattice_round]:
            pdf, hist, rw = lattice.sweep(pdf, spectrum, frac, hist, rw, step)
            lattice_round += 1
            curve = pdf.curve(hist)
            energy = objective(rw, spectrum.targets)
            state = snapshot()
            history.append(state)
            if rank(rw, spectrum.targets) < rank(best.rw, spectrum.targets):
                best, best_hist = state, hist.copy()
            continue
        if step == moves:
            break
        step += 1
        atom = rng.integers(pdf.n)
        # A uniform choice over other *indices* retains repeated MD samples.
        candidate = rng.integers(len(frames) - 1)
        candidate += int(candidate >= source[atom])
        position = frames[candidate, atom]
        change = pdf.change(frac, atom, position, limits, reference_cell)
        if change is None:
            rejected += 1
        else:
            trial_curve = curve + pdf.curve(change, delta=True)
            trial_rw = spectrum.rw(trial_curve)
            trial_energy = objective(trial_rw, spectrum.targets)
            cost = trial_energy - energy
            temp = temperature * 0.01 ** (step / moves)
            # A feasible proposal is always retained, even if a mean score worsens.
            if (
                spectrum.converged(trial_rw)
                or cost <= 0
                or rng.random() < np.exp(-0.5 * cost / temp)
            ):
                accepted += 1
                source[atom] = candidate
                frac[atom] = position
                hist += change
                curve, rw, energy = trial_curve, trial_rw, trial_energy
                if rank(rw, spectrum.targets) < rank(best.rw, spectrum.targets):
                    best = snapshot()
                    best_hist = hist.copy()
        if step % save_every == 0 or step == moves or spectrum.converged(rw):
            if not np.array_equal(frac, frames[source, np.arange(pdf.n)]):
                raise ArithmeticError("A sampled atom left its MD support.")
            if np.any(hist < 0) or not np.allclose(curve, pdf.curve(hist), atol=1e-9, rtol=1e-10):
                raise ArithmeticError("Incremental PDF drift at a checkpoint.")
            history.append(snapshot())
            print(f"{step} attempts, {accepted} accepted, best Rw (%) {best.rw}", flush=True)
    if all(h.key != best.key for h in history):
        history.append(best)
        history.sort(key=lambda h: h.key)
    return (
        best,
        best_hist,
        history,
        dict(attempts=step, accepted=accepted, contact_rejections=rejected),
    )


def save_trajectories(out, model, unit, matrix, frames, times, best, history):
    """Keep physical MD time and the RMC search path in different trajectories."""
    copies = round(np.linalg.det(matrix))
    with (out / "md_unitcell.xyz").open("w", encoding="ascii") as md:
        for index, frac in enumerate(frames):
            stamp = "" if times[index] is None else f" Time={float(times[index]):.16g}"
            write_xyz(
                md,
                unit.cell,
                wrap(frac @ matrix),
                model,
                np.full(len(frac), index),
                f"MD={index + 1} copies={copies}{stamp}",
            )
    with (
        (out / "rmc_supercell.xyz").open("w", encoding="ascii") as large,
        (out / "rmc_unitcell.xyz").open("w", encoding="ascii") as folded,
    ):
        for snapshot in history:
            frac = snapshot.positions(frames)
            metadata = f"RMC_step={snapshot.step} lattice_round={snapshot.lattice_round}"
            write_xyz(large, snapshot.cell, frac, model, snapshot.source, metadata)
            write_xyz(
                folded,
                np.linalg.solve(matrix, snapshot.cell),
                wrap(frac @ matrix),
                model,
                snapshot.source,
                f"{metadata} copies={copies}",
            )
    frac = best.positions(frames)
    best_unit = np.linalg.solve(matrix, best.cell)
    with (out / "best.xyz").open("w", encoding="ascii") as stream:
        write_xyz(
            stream,
            best.cell,
            frac,
            model,
            best.source,
            f"RMC_step={best.step} lattice_round={best.lattice_round}",
        )
    folded = wrap(frac @ matrix)
    residual = (frac @ best.cell - folded @ best_unit) @ np.linalg.inv(best_unit)
    error = float(np.max(np.abs(residual - np.rint(residual))))
    if error > 1e-4:
        raise ArithmeticError("Folding does not preserve periodic equivalence.")
    write_cloud(
        out / "unitcell_accumulated_atoms.cif", best_unit, [folded], model.species, copies, 1
    )
    samples = (wrap(h.positions(frames) @ matrix) for h in history)
    write_cloud(
        out / "rmc_accumulated.cif", best_unit, samples, model.species, copies, len(history)
    )
    return error


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(2**20):
            h.update(chunk)
    return h.hexdigest()


def counter(engine, executable, spectrum, out):
    if engine == "numba":
        try:
            from fast_pairs import histogram
        except ImportError as exc:
            raise ValueError("--engine numba needs the optional numba package.") from exc

    def count(pdf, frac, stage):
        if engine == "python":
            return pdf.histogram(frac)
        if engine == "numba":
            return histogram(pdf, frac)
        if stage == "simulation" and contact_limits(frac, pdf.cell, pdf.types).min() < pdf.dr / 2:
            raise ValueError("Overlapping atoms or unresolved distance in MD trajectory.")
        return native_histogram(pdf, spectrum, frac, executable, out / f"{stage}.log")

    return count


def fit(args, model, unit, matrix, spectrum, pdf, histogram, out):
    mapping = site_mapping(model, unit, matrix)
    evaluate = calculator(args.nep, model.species) if args.nep else None
    bounds = TrajectoryBounds(model, pdf, mapping) if args.strategy == "auto" else None
    with trajectory(args.dump, model, pdf, bounds) as (frames, contacts, times, rms):
        limits = contacts.limits
        lattice = None
        if not args.fixed_cell:
            lattice = LatticeSearch(
                np.linalg.solve(matrix, model.cell),
                matrix,
                args.lattice_rounds,
                args.strain_limit,
                args.angle_limit if args.refine_angles else 0.0,
                histogram,
                minimum_contact=limits.min(),
            )
        start = int(np.argmin(rms))
        potential = PotentialGuard(evaluate, frames, start) if evaluate else None
        out.mkdir(exist_ok=True, parents=True)
        print(f"Using complete MD frame {start + 1}/{len(frames)} closest to model.xyz", flush=True)
        first = histogram(pdf, frames[start], "initial")
        save_every = args.save_every or max(1, (args.moves + 19) // 20)
        if bounds:
            with (out / "decisions.jsonl").open("w", encoding="utf-8") as log:
                best, incremental, history, stats = optimize_auto(
                    pdf,
                    spectrum,
                    frames,
                    start,
                    first,
                    args.moves,
                    args.seed,
                    save_every,
                    lattice,
                    bounds,
                    histogram,
                    log,
                    args.patience,
                    potential,
                )
        else:
            best, incremental, history, stats = optimize(
                pdf,
                spectrum,
                frames,
                limits,
                start,
                first,
                args.moves,
                args.seed,
                save_every,
                lattice,
            )
            stats["stop_reason"] = (
                "converged" if spectrum.converged(best.rw) else "budget_exhausted"
            )
        final = best.positions(frames)
        if bounds and bounds.violation(final):
            raise ArithmeticError("Best structure violates the learned MD bounds.")
        if potential:
            check = potential.check(final, best.cell)
            if check["rejection"]:
                raise ArithmeticError("Best structure failed the final NEP check.")
            stats["potential_check"] = dict(
                **check,
                frames=(potential.indices + 1).tolist(),
                tested_cells=len(potential.references),
            )
        refined = pdf.with_cell(best.cell)
        verified = histogram(refined, final, "best")
        if not np.array_equal(verified, incremental):
            raise ArithmeticError("Final histogram differs from the incremental counts.")
        curve = refined.curve(verified)
        rw = spectrum.rw(curve)
        if not np.allclose(best.rw, rw, rtol=1e-9, atol=1e-8):
            raise ArithmeticError("Final Rw failed full recomputation.")
        if spectrum.converged(best.rw) != spectrum.converged(rw):
            raise ArithmeticError("Recomputed Rw changed the convergence decision.")
        reference_contacts = contact_limits(final, model.cell, pdf.types)
        if np.any(reference_contacts < limits - 1e-9):
            raise ArithmeticError("Final hard contact constraint failed in the MD metric.")
        closest = contact_limits(final, best.cell, pdf.types)
        stretch = np.linalg.svd(np.linalg.solve(model.cell, best.cell), compute_uv=False).min()
        if np.any(closest < stretch * limits - 1e-8):
            raise ArithmeticError("Final minimum distance violates the affine lower bound.")
        error = save_trajectories(out, model, unit, matrix, frames, times, best, history)
        saved = next(xyz_frames(out / "best.xyz"))
        saved_sources = np.loadtxt(out / "best.xyz", skiprows=2, usecols=5, dtype=int, ndmin=1) - 1
        expected_ids = model.ids if model.ids is not None else np.arange(1, pdf.n + 1)
        if not (
            np.array_equal(saved.ids, expected_ids)
            and np.array_equal(saved.species, model.species)
            and np.array_equal(saved_sources, best.source)
            and np.allclose(saved.cell, best.cell, rtol=1e-12, atol=1e-12)
        ):
            raise ArithmeticError("Exported atom IDs, cell or MD frame numbers differ.")
        delta = saved.frac - frames[saved_sources, np.arange(pdf.n)]
        support_error = float(np.max(abs(delta - np.rint(delta))))
        if support_error > 1.0e-9:
            raise ArithmeticError("Exported positions left their fractional MD support.")
        # Compare positions in the original metric to isolate the ionic motion.
        final_rms = periodic_rms(saved.frac, model.frac, model.cell)
        rms_range = [min(rms), max(rms)]
        rms_in_range = rms_range[0] - 1e-9 <= final_rms <= rms_range[1] + 1e-9
        if not rms_in_range:
            print("Warning: RMS displacement is outside the MD frame range.", flush=True)
        neighbors = contacts.check(final)
        outside = any(item["ranks_outside_md"] for item in neighbors)
        if outside:
            print(
                "Warning: nearest-neighbor counts exceed the MD short-distance envelope.",
                flush=True,
            )
        if bounds and (outside or not rms_in_range):
            raise ArithmeticError("Exported structure failed trajectory diagnostics.")
        write_rmc6f(out / "best.rmc6f", refined, final, mapping=mapping)
        columns = [spectrum.r, spectrum.obs, curve, spectrum.obs - curve]
        header = "r_A,Gobs,Gcalc,Gobs_minus_Gcalc"
        if spectrum.sigma is not None:
            columns.append(spectrum.sigma)
            header += ",sigma"
        np.savetxt(
            out / "fit.csv",
            np.column_stack(columns),
            delimiter=",",
            comments="",
            fmt="%.17g",
            header=header,
        )
        best_unit = np.linalg.solve(matrix, best.cell)
        initial = np.array(cell_parameters(np.linalg.solve(matrix, model.cell)))
        refined_parameters = np.array(cell_parameters(best_unit))
        strains = refined_parameters[:3] / initial[:3] - 1
        angles = refined_parameters[3:] - initial[3:]
        length_limit = lattice.strain_limit if lattice else 0.0
        angle_limit = lattice.angle_limit if lattice else 0.0
        if np.any(abs(strains) > length_limit + 1e-12) or np.any(abs(angles) > angle_limit + 1e-9):
            raise ArithmeticError("Refined lattice exceeds the prescribed bounds.")
        np.savetxt(
            out / "lattice.csv",
            np.array(
                [
                    [
                        h.step,
                        h.lattice_round,
                        *cell_parameters(np.linalg.solve(matrix, h.cell)),
                        *h.rw,
                    ]
                    for h in history
                ]
            ),
            delimiter=",",
            comments="",
            fmt="%.17g",
            header="ion_moves,lattice_round,a_A,b_A,c_A,alpha_deg,beta_deg,gamma_deg,Rw_1_4,Rw_1_10,Rw_full",
        )
        order = ["1-4", "1-10", "full"]
        summary = dict(
            converged=spectrum.converged(rw),
            strategy=args.strategy,
            potential_screened=potential is not None,
            physical_bounds=bounds.report(final) if bounds else None,
            **stats,
            seed=args.seed,
            move_budget=args.moves,
            save_every=save_every,
            frames=len(frames),
            initial_md_frame=start + 1,
            initial_rms_to_model_A=rms[start],
            best_atoms_per_md_frame=np.bincount(best.source, minlength=len(frames)).tolist(),
            rmc6f_site_mapping="POSCAR" if mapping is not None else "explicit P1",
            supercell_matrix=matrix.tolist(),
            lattice_mode=(
                "fixed" if not lattice else ("abc_angles" if args.refine_angles else "abc")
            ),
            strain_limit=length_limit,
            angle_limit_deg=angle_limit,
            relative_length_change=strains.tolist(),
            angle_change_deg=angles.tolist(),
            lattice_sweeps=lattice.log if lattice else [],
            initial_unit_cell_A=unit.cell.tolist(),
            refined_unit_cell_A=best_unit.tolist(),
            refined_cell_parameters=refined_parameters.tolist(),
            supercell_A=best.cell.tolist(),
            number_density_A3=refined.density,
            pdf_tiling=refined.tile.tolist(),
            fold_error_fractional=error,
            support_coordinates="fractional",
            limits_A=limits.tolist(),
            source_max_error_fractional=support_error,
            hard_constraints_verified=True,
            reference_metric_rms_A=final_rms,
            md_frame_rms_range_A=rms_range,
            within_md_rms_range=rms_in_range,
            nearest_neighbor_check=neighbors,
            within_md_short_contact_envelope=not outside,
            trajectory_diagnostics_passed=rms_in_range and not outside,
            reference_metric_contacts_A=reference_contacts.tolist(),
            affine_minimum_bounds_A=(stretch * limits).tolist(),
            final_contacts_A=closest.tolist(),
            histogram_verified=True,
            best_pair_count=int(verified.sum()),
            full_range_A=[float(spectrum.r[0]), float(spectrum.r[-1])],
            weighting="1/sigma^2" if args.use_sigma else "uniform",
            points=dict(zip(order, spectrum.points)),
            targets_percent=dict(zip(order, spectrum.targets.tolist())),
            passed=dict(zip(order, (rw <= spectrum.targets).tolist())),
            initial_rw_percent=dict(zip(order, history[0].rw.tolist())),
            rw_percent=dict(zip(order, rw.tolist())),
            best_step=best.step,
            best_lattice_round=best.lattice_round,
            snapshots=[
                dict(
                    step=h.step,
                    lattice_round=h.lattice_round,
                    rw_percent=h.rw.tolist(),
                    supercell_A=h.cell.tolist(),
                )
                for h in history
            ],
        )
    print(
        summary["stop_reason"],
        "Best Rw (%)",
        summary["rw_percent"],
        flush=True,
    )
    return summary


def run(args):
    sim = args.task == "simulate"
    if args.nep and (sim or args.strategy != "auto"):
        raise ValueError("--nep requires --task fit --strategy auto.")
    out = args.out or Path("simulation" if sim else "fit")
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(f"Use an empty --out folder to protect existing files: {out}")
    if args.stride < 1 or (not sim and (args.stride != 1 or args.rmax is not None)):
        raise ValueError("--stride must be positive. --stride and --rmax are for simulation only.")
    if sim and (args.use_sigma or args.refine_angles or args.fixed_cell):
        raise ValueError("Sigma weighting and lattice options require --task fit.")
    if args.moves < 0 or args.seed < 0 or (args.save_every is not None and args.save_every < 1):
        raise ValueError("Invalid move budget, seed, or snapshot interval.")
    if args.patience < 1:
        raise ValueError("--patience must be a positive number of proposals.")
    if args.lattice_rounds < 1 or not 0 < args.strain_limit < 1 or not 0 < args.angle_limit < 180:
        raise ValueError(
            "Require positive lattice rounds, 0 < strain limit < 1 and 0 < angle limit < 180."
        )
    engine = args.engine or ("python" if sim and not args.rmcprofile else "rmcprofile")
    if engine != "rmcprofile" and args.rmcprofile:
        raise ValueError("Choose the native engine to use --rmcprofile.")
    executable = find_executable(args.rmcprofile) if engine == "rmcprofile" else None
    if sim:
        model, frames, paths = simulation.inputs(args)
        spectrum = simulation.grid(args, model)
    else:
        unit = read_poscar(args.unit)
        model, matrix = read_model(args.model, unit, args.repeats)
        spectrum = read_spectrum(args.gr, args.targets, args.use_sigma)
        paths = {k: getattr(args, k) for k in ("model", "dump", "unit", "gr")}
        if args.nep:
            paths["nep"] = args.nep
    values = dict(pair.split("=") for pair in args.b)
    if len(values) != len(args.b):
        raise ValueError("Repeated --b scattering length override.")
    pdf = PairPDF(
        model,
        spectrum,
        dr=args.dr,
        support=args.support,
        qmin=args.qmin,
        qmax=args.qmax,
        window=args.window,
        qdamp=args.qdamp,
        lengths={k: float(v) for k, v in values.items()},
    )
    histogram = counter(engine, executable, spectrum, out)
    print(
        f"{pdf.n} atoms, PDF support {pdf.r[-1]:g} angstrom, periodic tiling {pdf.tile}", flush=True
    )
    if sim:
        out.mkdir(exist_ok=True, parents=True)
        summary = simulation.simulate(frames, model, pdf, histogram, out, args.stride)
        summary["pdf_tiling"] = pdf.tile.tolist()
    else:
        summary = fit(args, model, unit, matrix, spectrum, pdf, histogram, out)
    summary.update(
        task=args.task,
        engine=engine,
        atoms=pdf.n,
        input_sha256={k: digest(path) for k, path in paths.items()},
        atom_mapping="id" if model.ids is not None else "row",
        periodic_support_A=float(pdf.r[-1]),
        dr_A=args.dr,
        qmin=args.qmin,
        qmax=args.qmax,
        qdamp=args.qdamp,
        window=args.window,
        elements=pdf.labels,
        b_fm=pdf.b.tolist(),
    )
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return summary


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--task",
        choices=["simulate", "fit"],
        default="fit",
        help="Average the MD PDF or refine the cell and ions (default: fit)",
    )
    p.add_argument("--model", type=Path, default=Path("model.xyz"))
    p.add_argument("--dump", type=Path, default=Path("dump.xyz"))
    p.add_argument("--unit", type=Path, default=Path("POSCAR"))
    p.add_argument(
        "--gr", type=Path, default=Path("G.dat"), help="r G(r) [sigma] in angstrom units"
    )
    p.add_argument("--out", type=Path, help="Empty output directory (default: simulation or fit)")
    p.add_argument("--repeats", type=int, nargs=3, help="Diagonal repetitions for plain XYZ")
    p.add_argument(
        "--engine",
        choices=["rmcprofile", "python", "numba"],
        help="Default: python for simulate, rmcprofile for fit",
    )
    p.add_argument("--rmcprofile", type=Path, help="RMCProfile 6.7.9 executable")
    p.add_argument("--b", action="append", default=[], metavar="ELEMENT=FM")
    p.add_argument("--dr", type=float, default=0.005, help="Pair histogram spacing (angstrom)")
    p.add_argument("--support", type=float, help="Pair histogram radius (angstrom)")
    p.add_argument("--window", choices=["lorch", "box"], default="lorch")
    p.add_argument("--qmin", type=float, default=0.45)
    p.add_argument("--qmax", type=float, default=31.5)
    p.add_argument("--qdamp", type=float, default=0.0)
    p.add_argument("--use-sigma", action="store_true")
    p.add_argument(
        "--targets",
        nargs=3,
        type=float,
        default=DEFAULT_TARGETS,
        metavar=("RW_1_4", "RW_1_10", "RW_FULL"),
        help="Inclusive Rw limits in percent (default: 2 4 5)",
    )
    p.add_argument("--moves", type=int, default=50000)
    p.add_argument(
        "--nep", type=Path, help="Optional NEP model for energy and force checks in auto mode"
    )
    p.add_argument(
        "--strategy",
        choices=["auto", "classic"],
        default="auto",
        help="Automatic adaptive search or the original single-ion annealing",
    )
    p.add_argument(
        "--patience",
        type=int,
        default=40,
        help="Auto mode: consecutive proposals without improvement before a restart",
    )
    p.add_argument("--save-every", type=int, help="Snapshot interval in attempted moves")
    p.add_argument("--seed", type=int, default=42)
    sim = p.add_argument_group("trajectory simulation")
    sim.add_argument(
        "--rmax", type=float, help="Last simulated r in angstrom, rounded down to the grid"
    )
    sim.add_argument(
        "--stride", type=int, default=1, help="Use every kth frame starting at frame 1"
    )
    cell = p.add_argument_group("lattice refinement")
    mode = cell.add_mutually_exclusive_group()
    mode.add_argument("--fixed-cell", action="store_true", help="Refine only the ionic positions")
    mode.add_argument("--refine-angles", action="store_true", help="Also refine alpha, beta, gamma")
    cell.add_argument(
        "--strain-limit",
        type=float,
        default=0.03,
        help="Length bounds relative to MD (default: 0.03)",
    )
    cell.add_argument(
        "--angle-limit", type=float, default=2.0, help="Angle bounds in degrees (default: 2)"
    )
    cell.add_argument(
        "--lattice-rounds", type=int, default=6, help="Cell sweeps interleaved with ion moves"
    )
    return p


def main():
    p = parser()
    try:
        summary = run(p.parse_args())
    except (ValueError, OSError, RuntimeError, ArithmeticError) as exc:
        p.error(str(exc))
    return 0 if summary["task"] == "simulate" or summary["converged"] else 3


if __name__ == "__main__":
    raise SystemExit(main())
