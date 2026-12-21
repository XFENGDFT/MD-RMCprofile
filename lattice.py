"""Bounded lattice sweeps in the basis of the unexpanded VASP cell."""

from dataclasses import dataclass, field
from itertools import combinations
from typing import Callable

import numpy as np

from structures import cell_parameters


def unit_vectors(reference, strain, angle_change):
    """Scale the three direct vectors. Preserve orientation when changing angles."""
    scaled = reference * (1.0 + np.asarray(strain)[:, None])
    if not np.any(angle_change):
        return scaled
    lengths = np.linalg.norm(scaled, axis=1)
    angles = np.array(cell_parameters(reference)[3:]) + angle_change
    if np.any(angles <= 0) or np.any(angles >= 180):
        raise ValueError("Cell angles must be between 0 and 180 degrees.")
    alpha, beta, gamma = np.cos(np.deg2rad(angles))
    gram = np.array([[1, gamma, beta], [gamma, 1, alpha], [beta, alpha, 1]])
    # A = L R, with L the positive lower Cholesky factor and R orthogonal.
    orientation = np.linalg.solve(np.linalg.cholesky(reference @ reference.T), reference)
    return (lengths[:, None] * np.linalg.cholesky(gram)) @ orientation


def objective(rw, targets):
    return float(np.mean((rw / targets) ** 2))


def rank(rw, targets):
    return float(np.max(rw / targets)), objective(rw, targets)


def balanced_rank(rw, targets):
    """Measure joint distance to the acceptable region before breaking ties."""
    excess = np.maximum(rw / targets - 1.0, 0.0)
    return float(excess @ excess), *rank(rw, targets)


@dataclass
class LatticeSearch:
    reference: np.ndarray
    matrix: np.ndarray
    rounds: int
    strain_limit: float
    angle_limit: float
    histogram: Callable
    minimum_contact: float = np.inf
    offsets: np.ndarray = field(default_factory=lambda: np.zeros(6))
    log: list = field(default_factory=list)
    evaluations: int = 0
    invalid: int = 0

    def sweep(self, pdf, spectrum, frac, hist, rw, step, *, prefer_rank=False, potential=None):
        """One bounded pattern search. Recompute every trial from fractional positions."""
        score = balanced_rank if prefer_rank else objective
        trials = []
        level = len(self.log)
        # Revisit the coarse scale after ions have had a chance to move.
        spacing = 0.5 ** max(level, 1)
        scales = np.repeat([self.strain_limit, self.angle_limit], 3)
        axes = np.eye(6)
        probes = []
        if level == 0:
            # A common metric change can shift distant peaks by a whole peak width.
            probes.append(axes[:3].sum(axis=0))
            if self.angle_limit:
                # Two shears can compensate one another. Test these directions
                # about the original cell before changing individual lengths.
                probes.extend(axes[3:])
                for first, second in combinations(axes[3:], 2):
                    probes.extend((first + second, first - second))
        directions = probes + list(axes[: 6 if self.angle_limit else 3])
        seen = {tuple(self.offsets)}
        previous = self.offsets
        for index, direction in enumerate(directions):
            center = previous if index < len(probes) else self.offsets
            increments = (spacing, -spacing)
            if level == 0 and index == 0:
                increments += (1.0, -1.0)
            for shift in increments:
                trial = np.clip(center + shift * direction, -1.0, 1.0)
                if tuple(trial) in seen:
                    continue
                seen.add(tuple(trial))
                delta = scales * trial
                try:
                    unit = unit_vectors(self.reference, delta[:3], delta[3:])
                    cell = self.matrix @ unit
                    candidate = pdf.with_cell(cell)
                    deformation = np.linalg.solve(self.matrix @ self.reference, cell)
                    stretch = np.linalg.svd(deformation, compute_uv=False).min()
                    if stretch * self.minimum_contact < pdf.dr / 2:
                        raise ValueError("Affine lower bound falls in the zero-distance bin.")
                except (ValueError, np.linalg.LinAlgError):
                    self.invalid += 1
                    if prefer_rank:
                        trials.append(
                            dict(offsets=trial.tolist(), accepted=False, reason="invalid_cell")
                        )
                    continue
                counts = self.histogram(candidate, frac, "lattice")
                errors = spectrum.rw(candidate.curve(counts))
                self.evaluations += 1
                accept = spectrum.converged(errors) or score(errors, spectrum.targets) < score(
                    rw, spectrum.targets
                )
                physical = potential.check(frac, cell) if accept and potential else None
                if physical and physical["rejection"]:
                    accept = False
                if prefer_rank:
                    trials.append(
                        dict(
                            offsets=trial.tolist(),
                            rw_percent=errors.tolist(),
                            accepted=accept,
                            potential=physical,
                        )
                    )
                if accept:
                    pdf, hist, rw = candidate, counts, errors
                    self.offsets = trial
                if spectrum.converged(rw):
                    break
            if spectrum.converged(rw):
                break
        unit = np.linalg.solve(self.matrix, pdf.cell)
        self.log.append(
            dict(
                round=level + 1,
                after_ion_moves=step,
                unit_cell_A=unit.tolist(),
                parameters=cell_parameters(unit),
                rw_percent=rw.tolist(),
                changed=not np.array_equal(previous, self.offsets),
                evaluations=self.evaluations,
                invalid_cells=self.invalid,
                trials=trials,
            )
        )
        print(
            f"Cell sweep {level+1}: {np.round(cell_parameters(unit), 6)}, Rw (%) {rw}", flush=True
        )
        return pdf, hist, rw
