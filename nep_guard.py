"""Optional static energy and force screening at matched lattice parameters."""

import numpy as np


def calculator(path, species):
    try:
        from ase import Atoms
        from calorine.calculators import CPUNEP
    except ImportError as exc:
        raise ValueError("--nep requires Calorine with CPUNEP and ASE.") from exc
    model = CPUNEP(str(path))
    if not set(species).issubset(model.supported_species):
        raise ValueError("The NEP potential is missing one or more elements.")

    def evaluate(frac, cell):
        atoms = Atoms(list(species), scaled_positions=frac, cell=cell, pbc=True)
        atoms.calc = model
        energy = atoms.get_potential_energy() / len(frac)
        force = atoms.get_forces()
        return energy, float(np.sqrt(np.mean(np.sum(force**2, axis=1))))

    return evaluate


class PotentialGuard:
    """Compare with intact MD frames deformed to exactly the trial cell."""

    def __init__(self, evaluate, frames, start):
        self.evaluate = evaluate
        self.frames = frames
        sample = np.rint(np.linspace(0, len(frames) - 1, min(32, len(frames)))).astype(int)
        self.indices = np.unique(np.r_[sample, start])
        self.references = {}

    def check(self, frac, cell):
        key = cell.tobytes()
        if key not in self.references:
            values = np.array([self.evaluate(self.frames[i], cell) for i in self.indices])
            if not np.isfinite(values).all():
                raise ArithmeticError("Nonfinite NEP result for an MD reference.")
            self.references[key] = values.max(axis=0)
        upper = self.references[key]
        energy, rms = self.evaluate(frac, cell)
        if not np.isfinite([energy, rms]).all():
            raise ArithmeticError("Nonfinite NEP result for an RMC candidate.")
        reason = None
        if energy > upper[0] + 1e-9:
            reason = "nep_energy"
        elif rms > upper[1] + 1e-9:
            reason = "nep_force"
        return dict(
            energy_eV_atom=float(energy),
            force_rms_eV_A=float(rms),
            max_md_energy_eV_atom=float(upper[0]),
            max_md_force_rms_eV_A=float(upper[1]),
            rejection=reason,
        )
