"""Reduced neutron PDF on the RMCProfile histogram grid, in angstrom units."""

from copy import copy
from itertools import product

import numpy as np
from scipy.fft import rfft, irfft, next_fast_len
from scipy.special import sici

from structures import check_cell, face_heights

DEFAULT_TARGETS = (2.0, 4.0, 5.0)

# Bound coherent scattering lengths in fm, from the NIST NCNR table.
SCATTERING = {
    "H": -3.739,
    "D": 6.671,
    "Li": -1.90,
    "C": 6.646,
    "N": 9.36,
    "O": 5.803,
    "F": 5.654,
    "Na": 3.63,
    "Mg": 5.375,
    "Al": 3.449,
    "Si": 4.1491,
    "P": 5.13,
    "S": 2.847,
    "Cl": 9.577,
    "K": 3.67,
    "Ca": 4.70,
    "Ti": -3.438,
    "Cr": 3.635,
    "Mn": -3.73,
    "Fe": 9.45,
    "Co": 2.49,
    "Ni": 10.3,
    "Cu": 7.718,
    "Zn": 5.680,
    "Ga": 7.288,
    "Ge": 8.185,
    "As": 6.58,
    "Se": 7.970,
    "Br": 6.795,
    "Ag": 5.922,
    "Sn": 6.225,
    "Te": 5.80,
    "I": 5.28,
    "Cs": 5.42,
    "Pb": 9.405,
    "Bi": 8.532,
}


class Spectrum:
    """Keep every supplied observation. Only calculated values are interpolated."""

    def __init__(self, data, targets=DEFAULT_TARGETS, use_sigma=False):
        if (
            data.ndim != 2
            or len(data) < 2
            or data.shape[1] not in (2, 3)
            or not np.isfinite(data).all()
        ):
            raise ValueError("Expected finite columns r, G(r), and optionally sigma.")
        self.r, self.obs = data[:, :2].T
        self.sigma = data[:, 2] if data.shape[1] == 3 else None
        if self.sigma is not None and np.any(self.sigma <= 0):
            raise ValueError("Uncertainties must be positive.")
        if use_sigma and self.sigma is None:
            raise ValueError("--use-sigma requires a third column.")
        if self.r[0] < 0 or np.any(np.diff(self.r) <= 0):
            raise ValueError("Experimental radii must be nonnegative and increasing.")
        tolerance = min(0.05, np.median(np.diff(self.r)) / 2) + 1e-9
        if self.r[0] > 1 + tolerance or self.r[-1] < 10 - tolerance:
            raise ValueError("The observation grid must cover both 1-4 and 1-10 angstrom.")
        self.targets = np.asarray(targets, float)
        if (
            self.targets.shape != (3,)
            or not np.isfinite(self.targets).all()
            or min(self.targets) <= 0
        ):
            raise ValueError("Provide three positive Rw limits in percent.")
        masks = [(self.r >= 1 - 1e-10) & (self.r <= end + 1e-10) for end in (4, 10)]
        masks.append(np.ones_like(self.r, dtype=bool))
        self.points = [int(mask.sum()) for mask in masks]
        weights = 1 / self.sigma**2 if use_sigma else np.ones_like(self.r)
        factors = np.asarray(masks) * weights
        norms = factors @ self.obs**2
        if min(self.points) < 2 or np.any(norms <= 0) or not np.isfinite(norms).all():
            raise ValueError("Too few points or zero G(r) norm in an Rw interval.")
        self.factors = factors / norms[:, None]

    def rw(self, curve):
        result = 100 * np.sqrt(self.factors @ (self.obs - curve) ** 2)
        if not np.isfinite(result).all():
            raise ArithmeticError("Nonfinite Rw.")
        return result

    def converged(self, rw):
        return bool(np.all(np.asarray(rw) <= self.targets))


def read_spectrum(path, targets, use_sigma):
    with path.open(encoding="utf-8-sig") as stream:
        first = stream.readline().split()
        if len(first) == 1 and first[0].isdigit():
            count = int(first[0])
            stream.readline()  # RMCProfile title
            data = np.loadtxt(stream, ndmin=2)
            if len(data) != count:
                raise ValueError("The .gr header count differs from its data.")
        else:
            stream.seek(0)
            data = np.loadtxt(stream, ndmin=2)
    return Spectrum(data, targets, use_sigma)


class FourierWindow:
    """Q-window convolution with the odd extension of the reduced PDF."""

    def __init__(self, n, dr, qmin, qmax, window):
        if not 0 <= qmin < qmax < np.pi / dr:
            raise ValueError("Require 0 <= Qmin < Qmax < pi/dr.")
        self.n = n
        x = np.arange(-2 * n, 2 * n + 1) * dr
        if window == "lorch":
            a = np.pi / qmax

            def primitive(q):
                return (sici((a + x) * q)[0] + sici((a - x) * q)[0]) / (2 * np.pi * a)

        elif window == "box":

            def primitive(q):
                return q / np.pi * np.sinc(q * x / np.pi)

        else:
            raise ValueError("Unknown Q window.")
        self.size = next_fast_len(6 * n + 1, real=True)
        self.kernel = rfft(dr * (primitive(qmax) - primitive(qmin)), self.size)

    def apply(self, raw):
        odd = np.concatenate((-raw[::-1], [0.0], raw))
        filtered = irfft(rfft(odd, self.size) * self.kernel, self.size)
        return filtered[3 * self.n + 1 : 4 * self.n + 1]


class PairPDF:
    """Each histogram entry counts an unordered pair once per original box."""

    def __init__(self, model, spectrum, *, dr, support, qmin, qmax, window, qdamp, lengths):
        self.cell = model.cell
        self.labels = list(dict.fromkeys(model.species.tolist()))
        self.types = np.array([self.labels.index(s) for s in model.species])
        self.counts = np.bincount(self.types)
        self.n = len(self.types)
        if set(lengths) - set(self.labels):
            raise ValueError("Scattering override for an element absent from the model.")
        table = SCATTERING | lengths
        missing = set(self.labels) - table.keys()
        if missing:
            raise ValueError(f"Specify --b Element=fm for {sorted(missing)}.")
        self.b = np.array([table[s] for s in self.labels])
        mean = self.counts @ self.b / self.n
        if not np.isfinite(self.b).all() or abs(mean) < 1e-10:
            raise ValueError("Undefined mean coherent scattering length.")
        a, b = np.triu_indices(len(self.labels))
        self.pairs = (a, b)
        self.pair_index = np.empty((len(self.labels), len(self.labels)), int)
        self.pair_index[a, b] = self.pair_index[b, a] = np.arange(len(a))
        self.pair_weights = 2 * self.b[a] * self.b[b] / (self.n * mean**2)
        self.coefficients = (
            (2 - (a == b).astype(int))
            * self.b[a]
            * self.b[b]
            * (self.counts[a] * self.counts[b] / (self.n * mean) ** 2)
        )
        self.dr = dr
        self.obs_r = spectrum.r
        if not np.isfinite([dr, qdamp, qmin, qmax]).all() or dr <= 0 or qdamp < 0:
            raise ValueError("Invalid histogram spacing or instrument parameters.")
        heights = face_heights(self.cell)
        if support is None:
            support = min(self.obs_r[-1] + 5.0, max(self.obs_r[-1] + 2.0, min(heights) / 2 - dr))
            support = min(support, min(heights) - 2 * dr)
        # A decimal limit and the same grid endpoint can differ by one ULP.
        if not np.isfinite(support) or np.nextafter(support, np.inf) < self.obs_r[-1]:
            raise ValueError("Radial support must cover the entire supplied spectrum.")
        self.size = int(np.ceil(support / dr - 1e-10))
        self.cutoff = (self.size + 0.5) * dr
        self._set_cell(self.cell)
        self.r = np.arange(1, self.size + 1) * dr
        self.shell = 4 * np.pi * dr * (self.r**2 + dr**2 / 12)
        self.factor = 4 * np.pi * self.r / self.shell
        self.filter = FourierWindow(self.size, dr, qmin, qmax, window)
        self.damping = np.exp(-0.5 * (qdamp * self.obs_r) ** 2)

    def _set_cell(self, cell):
        self.cell = check_cell(cell)
        self.volume = float(np.linalg.det(self.cell))
        self.density = self.n / self.volume
        heights = face_heights(self.cell)
        if self.cutoff >= min(heights):
            raise ValueError("Radial support reaches a self-image. Use a larger MD supercell.")
        self.tile = np.floor(2 * self.cutoff / heights).astype(int) + 1
        self.bounds = self.cutoff / heights
        self.offsets = [
            np.array(v)
            for v in product(*[(0,) if n == 1 else (0, -1, 1) for n in self.tile])
            if any(v)
        ]

    def with_cell(self, cell):
        """Retain composition, radial support and Q grid during lattice refinement."""
        result = copy(self)
        result._set_cell(cell)
        return result

    def partials(self, hist):
        """Dimensionless unwindowed g_ab on the pair grid."""
        a, b = self.pairs
        scale = self.volume * (1 + (a == b).astype(int)) / (self.counts[a] * self.counts[b])
        return hist * scale[:, None] / self.shell

    def curve(self, hist, *, delta=False):
        raw = np.einsum("i,ij->j", self.pair_weights, hist) * self.factor
        if not delta:
            raw -= 4 * np.pi * self.density * self.r
        values = self.filter.apply(raw)
        return np.interp(self.obs_r, np.r_[0.0, self.r], np.r_[0.0, values]) * self.damping

    def around(self, origin, others, kinds, floors=None, reference_cell=None):
        """Include all images in the radial support, even across a half-box face."""
        diff = others - origin
        diff -= np.rint(diff)
        hist = np.zeros(len(self.pair_weights) * self.size, dtype=np.int64)

        def accumulate(vectors, pairs, lower=None):
            cart = vectors @ self.cell
            d2 = np.einsum("ij,ij->i", cart, cart)
            if lower is not None:
                # Hard contacts are defined in the undeformed MD metric.
                ref = cart if reference_cell is None else vectors @ reference_cell
                if np.any(np.einsum("ij,ij->i", ref, ref) < np.maximum(lower - 1e-9, 0.0) ** 2):
                    return False
            inside = d2 < self.cutoff**2
            bins = np.floor(np.sqrt(d2[inside]) / self.dr + 0.5).astype(int) - 1
            if np.any(bins < 0):
                raise ValueError("An atom pair lies in the unresolved r=0 bin.")
            keep = bins < self.size
            indices = pairs[inside][keep] * self.size + bins[keep]
            hist[:] += np.bincount(indices, minlength=hist.size)
            return True

        if not accumulate(diff, kinds, floors):
            return None
        # Extra images cannot violate the hard core (at most half a face height).
        # A shifted fractional component bounds distance along its face normal.
        for image in self.offsets:
            keep = np.ones(len(diff), dtype=bool)
            for axis in np.flatnonzero(image):
                keep &= abs(diff[:, axis] + image[axis]) < self.bounds[axis]
            if keep.any():
                accumulate(diff[keep] + image, kinds[keep])
        return hist.reshape(-1, self.size)

    def histogram(self, frac):
        """Independent full sum, useful for small boxes or without RMCProfile."""
        hist = np.zeros((len(self.pair_weights), self.size), dtype=np.int64)
        for i, origin in enumerate(frac[:-1]):
            kinds = self.pair_index[self.types[i], self.types[i + 1 :]]
            hist += self.around(origin, frac[i + 1 :], kinds)
        return hist

    def change(self, frac, atom, position, limits, reference_cell=None):
        keep = np.arange(self.n) != atom
        others = frac[keep]
        kinds = self.pair_index[self.types[atom], self.types[keep]]
        floors = limits[self.types[atom], self.types[keep]]
        new = self.around(position, others, kinds, floors, reference_cell)
        if new is None:
            return None
        return new - self.around(frac[atom], others, kinds)
