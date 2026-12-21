"""Feedback-controlled refinement with discrete, atom-specific trajectory proposals."""

from collections import Counter
import json

import numpy as np

from guards import pairs_within
from lattice import balanced_rank
from structures import Snapshot, face_heights


def interval_weights(rw, targets):
    """Concentrate on unresolved intervals, keeping every interval active."""
    ratio = rw / targets
    pressure = np.maximum(ratio, 1.0)
    return pressure / pressure.sum()


def local_direction(pdf, spectrum, frac, curve, weights):
    """Approximate descent direction. Only the full forward model determines scores."""
    # Adjoint of interpolation and damping, including the fixed G(0)=0 entry.
    weight = (weights * (100 / spectrum.targets) ** 2) @ spectrum.factors
    residual = (curve - spectrum.obs) * weight * pdf.damping
    x = np.clip(pdf.obs_r / pdf.dr, 0, pdf.size)
    bins = np.floor(x).astype(int)
    adj = np.zeros(pdf.size + 1)
    np.add.at(adj, bins, residual * (1 - (x - bins)))
    np.add.at(adj, np.minimum(bins + 1, pdf.size), residual * (x - bins))
    slope = np.gradient(pdf.factor * pdf.filter.apply(adj[1:]), pdf.dr)
    radius = min(6.0, pdf.r[-1], min(face_heights(pdf.cell)) / 2)
    i, j, vec, d = pairs_within(frac, pdf.cell, radius)
    kinds = pdf.pair_index[pdf.types[i], pdf.types[j]]
    coef = np.interp(d, pdf.r, slope) * pdf.pair_weights[kinds] / d
    direction = np.zeros_like(frac)
    np.add.at(direction, i, -coef[:, None] * vec)
    np.add.at(direction, j, coef[:, None] * vec)
    length = np.sqrt(np.mean(np.sum(direction**2, axis=1)))
    if length:
        direction /= length
    return direction


def propose(frames, state, frac, pdf, rng, width, radius, direction):
    """Sample whole vectors. The current vector is always available to guided moves."""
    src = state.source.copy()
    if direction is None:
        atom = rng.integers(pdf.n)
        index = rng.integers(len(frames) - 1)
        src[atom] = index + int(index >= src[atom])
    else:
        active = rng.choice(pdf.n, size=width, replace=False)
        goal = direction[active] * radius
        best = np.sum(goal * goal, axis=1)
        # Read small, ordered batches from the disk-backed frame cache.
        sample = rng.choice(len(frames), min(64, len(frames)), replace=False)
        for index in np.sort(sample):
            delta = frames[index, active] - frac[active]
            distance = (delta - np.rint(delta)) @ pdf.cell - goal
            d2 = np.sum(distance * distance, axis=1)
            improve = d2 < best
            src[active[improve]] = index
            best[improve] = d2[improve]
    return src


def optimize_auto(
    pdf,
    spectrum,
    frames,
    start,
    hist,
    moves,
    seed,
    save_every,
    lattice,
    bounds,
    histogram,
    log,
    patience,
    potential=None,
):
    """Alternate cell and ionic proposals. Never carry failed constraints into a restart."""
    rng = np.random.default_rng(seed)
    targets = spectrum.targets
    rw = spectrum.rw(pdf.curve(hist))
    state = Snapshot(0, np.full(pdf.n, start, dtype=np.int64), rw, pdf.cell, 0)
    best = state
    best_hist = hist.copy()
    frac = state.positions(frames)
    if bounds.violation(frac):
        raise ArithmeticError("The initial MD frame failed its own trajectory checks.")
    history = [state]
    rejections = Counter()
    max_width = max(1, min(8192, pdf.n // 4))
    initial_width = max(1, min(2048, pdf.n // 16))
    width = initial_width
    max_radius = max(pdf.dr, float(bounds.upper[0]))
    radius = max(pdf.dr, max_radius / 4)
    rounds = lattice.rounds if lattice else 0
    step = sweep = accepted = moved = stale = restarts = next_sweep = 0
    direction = None
    stop = "budget_exhausted"

    def remember():
        nonlocal best, best_hist, stale
        if balanced_rank(state.rw, targets) < balanced_rank(best.rw, targets):
            best = state
            best_hist = hist.copy()
            stale = 0
            return True
        return False

    def record(event, **values):
        row = dict(
            event=event,
            step=step,
            lattice_round=sweep,
            stage=restarts + 1,
            rw_percent=state.rw.tolist(),
            best_rw_percent=best.rw.tolist(),
            best_step=best.step,
            best_lattice_round=best.lattice_round,
            **values,
        )
        log.write(json.dumps(row, allow_nan=False) + "\n")
        log.flush()

    def checkpoint():
        if history[-1].key != state.key:
            if not np.array_equal(frac, state.positions(frames)):
                raise ArithmeticError("The candidate is not supported by the MD samples.")
            if np.any(hist < 0):
                raise ArithmeticError("Negative pair count.")
            np.testing.assert_allclose(
                spectrum.rw(pdf.curve(hist)), state.rw, rtol=1e-10, atol=1e-8
            )
            history.append(state)

    initial = potential.check(frac, pdf.cell) if potential else None
    if initial and initial["rejection"]:
        raise ArithmeticError("The initial frame failed its own potential envelope.")
    record(
        "initial",
        potential=initial,
        seed=seed,
        initial_frame=int(start + 1),
        targets_percent=targets.tolist(),
        cell_A=pdf.cell.tolist(),
    )
    while not spectrum.converged(best.rw):
        if sweep < rounds and (step >= next_sweep or stale >= patience or step == moves):
            pdf, hist, rw = lattice.sweep(
                pdf, spectrum, frac, hist, state.rw, step, prefer_rank=True, potential=potential
            )
            sweep += 1
            state = Snapshot(step, state.source, rw, pdf.cell, sweep)
            direction = None
            improved = remember()
            record(
                "lattice",
                improved=improved,
                cell_A=pdf.cell.tolist(),
                trials=lattice.log[-1]["trials"],
            )
            checkpoint()
            next_sweep = min(moves, step + 2 ** min(20, sweep - 1))
            continue
        if step >= moves:
            break
        if stale >= patience:
            if restarts >= 2:
                stop = "stalled"
                break
            restarts += 1
            stale = 0
            width = max(1, initial_width // (2**restarts))
            radius = min(max_radius, radius * 2)
            pdf = pdf.with_cell(best.cell)
            hist = best_hist.copy()
            state = Snapshot(step, best.source, best.rw, best.cell, sweep)
            frac = state.positions(frames)
            direction = None
            record("restart", from_step=best.step, from_round=best.lattice_round)
        step += 1
        stale += 1
        w = interval_weights(state.rw, targets)
        guided = width > 1 and step % 5 != 0
        if guided and direction is None:
            direction = local_direction(pdf, spectrum, frac, pdf.curve(hist), w)
        src = propose(frames, state, frac, pdf, rng, width, radius, direction if guided else None)
        idx = np.flatnonzero(src != state.source)
        trial = frac.copy()
        trial[idx] = frames[src[idx], idx]
        unchanged = idx[np.all(trial[idx] == frac[idx], axis=1)]
        src[unchanged] = state.source[unchanged]
        changed = np.flatnonzero(src != state.source)
        rolled_back = 0
        if len(changed) > 1:
            undo = bounds.balance(frac, trial, changed)
            rolled_back = len(undo)
            src[undo] = state.source[undo]
            trial[undo] = frac[undo]
            changed = np.flatnonzero(src != state.source)
        reason = bounds.violation(trial) if changed.size else "no_change"
        if not changed.size and rolled_back:
            reason = "rms_rollback"
        trial_rw = None
        cost = None
        improved = False
        temperature = 0.0
        draw = probability = None
        physical = None
        if reason is None:
            if len(changed) == 1:
                i = changed[0]
                delta = pdf.change(frac, i, trial[i], bounds.contacts.limits, bounds.model.cell)
                if delta is None:
                    reason = "minimum_distance"
                else:
                    trial_hist = hist + delta
            else:
                trial_hist = histogram(pdf, trial, "proposal")
        if reason is None:
            trial_rw = spectrum.rw(pdf.curve(trial_hist))
            baseline = (state.rw / targets) ** 2
            cost = float(w @ ((trial_rw / targets) ** 2 - baseline))
            # A new best always wins. Otherwise allow an occasional uphill move
            # so discrete, correlated samples can escape a local minimum.
            temperature = max(1.0, float(w @ baseline)) / pdf.n * (1 - stale / patience) ** 2
            eligible = (
                balanced_rank(trial_rw, targets) < balanced_rank(best.rw, targets) or cost <= 0
            )
            if not eligible and temperature > 0:
                draw = rng.random()
                probability = float(np.exp(-cost / temperature))
                eligible = draw < probability
            if eligible and potential:
                physical = potential.check(trial, pdf.cell)
                reason = physical["rejection"]
            if not eligible:
                reason = "score"
            if reason is None:
                state = Snapshot(step, src, trial_rw, pdf.cell, sweep)
                frac = trial
                hist = trial_hist
                accepted += 1
                moved += len(changed)
                direction = None
                improved = remember()
        if reason is not None:
            rejections[reason] += 1
            state = Snapshot(step, state.source, state.rw, pdf.cell, sweep)
        record(
            "ions",
            mode="guided" if guided else "random",
            width=width if guided else 1,
            radius_A=radius if guided else None,
            changed=len(changed),
            rolled_back=rolled_back,
            atom_rows=(changed + 1).tolist(),
            source_frames=(src[changed] + 1).tolist(),
            accepted=reason is None,
            rejection=reason,
            potential=physical,
            improved=improved,
            weights=w.tolist(),
            cost=cost,
            temperature=temperature,
            uphill_probability=probability,
            random_draw=draw,
            trial_rw_percent=None if trial_rw is None else trial_rw.tolist(),
        )
        if guided:
            if reason == "no_change":
                radius = min(max_radius, 1.5 * radius)
            elif reason:
                width = max(2, width // 2) if width > 2 else 1
                radius = max(pdf.dr, radius * 0.75)
            else:
                width = min(max_width, width + max(1, width // 5))
                radius = min(max_radius, radius * 1.1)
        elif max_width > 1 and (reason is None or step % 5 == 0):
            width = min(max_width, width + 1)
        if step % save_every == 0:
            checkpoint()
            print(f"{step} proposals, {accepted} accepted, best Rw (%) {best.rw}", flush=True)
    if spectrum.converged(best.rw):
        stop = "converged"
    checkpoint()
    if all(h.key != best.key for h in history):
        history.append(best)
        history.sort(key=lambda h: h.key)
    record("stop", reason=stop)
    return (
        best,
        best_hist,
        history,
        dict(
            attempts=step,
            accepted=accepted,
            accepted_atom_updates=moved,
            contact_rejections=sum(
                rejections[k]
                for k in ("minimum_distance", "pair_counts", "nearest_neighbors", "coordination")
            ),
            rejections=dict(rejections),
            restarts=restarts,
            patience=patience,
            stop_reason=stop,
        ),
    )
