"""Learn hard bounds on group displacements and close contacts from MD alone."""

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from scipy.spatial import cKDTree

from structures import face_heights, periodic_squared, wrap


def pairs_within(frac, cell, radius):
    """Unique pairs strictly inside half the smallest face height."""
    heights = face_heights(cell)
    if radius > min(heights) / 2:
        raise ValueError("Short-range search would need additional images.")
    # In the fractional cell any contributing separation obeys |df_i| <= r/h_i.
    lengths = np.linalg.norm(cell, axis=1)
    if np.allclose(cell @ cell.T, np.diag(lengths**2), atol=1e-10, rtol=0):
        tree = cKDTree((wrap(frac) * lengths) % lengths, boxsize=lengths)
        bound = radius
    else:
        tree = cKDTree(wrap(frac), boxsize=1)
        bound = radius * np.linalg.norm(1 / heights)
    i, j = tree.query_pairs(bound + 1e-10, output_type="ndarray").T
    vector = frac[i] - frac[j]
    vector = (vector - np.rint(vector)) @ cell
    d = np.linalg.norm(vector, axis=1)
    keep = d < radius
    return i[keep], j[keep], vector[keep], d[keep]


class TrajectoryBounds:
    """All tests use original MD distances, independent of trial lattice strain."""

    def __init__(self, model, pdf, mapping):
        self.model = model
        self.pdf = pdf
        self.site = None if mapping is None else mapping[1] - 1
        self.names = ["all", *pdf.labels]
        if self.site is not None:
            self.names.extend(f"site_{k+1}" for k in range(self.site.max() + 1))
        self.lower = np.full(len(self.names), np.inf)
        self.upper = np.zeros_like(self.lower)
        limit = min(4.0 + pdf.dr / 2, min(face_heights(model.cell)) / 2)
        self.bins = min(pdf.size, max(0, int(np.floor(limit / pdf.dr - 0.5 + 1.0e-10))))
        self.radius = min(limit, (self.bins + 0.5) * pdf.dr)
        shape = (len(pdf.pair_weights), self.bins)
        self.high = np.zeros(shape, dtype=np.int64)
        self.low = np.full(shape, np.iinfo(np.int64).max, dtype=np.int64)
        self.total = np.zeros(shape, dtype=np.int64)
        self.count = 0

    def rms(self, frac):
        squared = periodic_squared(frac, self.model.frac, self.model.cell)
        means = np.bincount(self.pdf.types, weights=squared) / self.pdf.counts
        if self.site is not None:
            local = np.bincount(self.site, weights=squared) / np.bincount(self.site)
            means = np.r_[means, local]
        return np.sqrt(np.r_[squared.mean(), means])

    def cdf(self, frac):
        i, j, _, d = pairs_within(frac, self.model.cell, self.radius)
        p = self.pdf
        kinds = p.pair_index[p.types[i], p.types[j]]
        bins = np.floor(d / p.dr + 0.5).astype(int) - 1
        valid = (bins >= 0) & (bins < self.bins)
        dst = kinds[valid] * self.bins + bins[valid]
        counts = np.bincount(dst, minlength=self.high.size).reshape(self.high.shape)
        return counts.cumsum(axis=1)

    def observe(self, frac):
        values = self.rms(frac)
        self.lower = np.minimum(self.lower, values)
        self.upper = np.maximum(self.upper, values)
        cdf = self.cdf(frac)
        np.maximum(self.high, cdf, out=self.high)
        np.minimum(self.low, cdf, out=self.low)
        self.total += cdf
        self.count += 1
        return float(values[0])

    def prepare(self, contacts):
        if not self.count:
            raise ValueError("An empty trajectory has no physical reference.")
        self.contacts = contacts
        if not np.isfinite(contacts.limits).all():
            raise ValueError("Missing finite MD contact limits.")
        # Include the first bin above 0.25% of N. If never reached, check all bins.
        below = self.total <= self.count * self.pdf.n * 0.0025
        self.end = np.minimum(below.sum(axis=1), self.bins - 1)
        self.mask = np.arange(self.bins) <= self.end[:, None]
        self.shells = []
        if self.bins < 3:
            return
        # Infer a resolved first shell from each partial g(r). Only the
        # location of the minimum uses smoothing, never the counts or PDF.
        hist = np.diff(self.total, axis=1, prepend=0) / self.count
        partials = self.pdf.partials(np.pad(hist, ((0, 0), (0, self.pdf.size - self.bins))))[
            :, : self.bins
        ]
        for pair, partial in enumerate(partials):
            smooth = gaussian_filter1d(partial, 0.05 / self.pdf.dr)
            peaks = find_peaks(smooth, prominence=0.25)[0]
            dips = find_peaks(-smooth, prominence=0.15)[0]
            if len(peaks) and np.any(dips > peaks[0]):
                self.shells.append((pair, int(dips[dips > peaks[0]][0])))

    def balance(self, current, trial, changed):
        """Undo just enough proposed changes to respect the measured RMS ranges.

        The site, element and global constraints overlap. Restoring a row can
        affect more than one group, so the final candidate is always rechecked.
        """
        old = periodic_squared(current, self.model.frac, self.model.cell)
        delta = (
            periodic_squared(trial[changed], self.model.frac[changed], self.model.cell)
            - old[changed]
        )
        alive = np.ones(len(changed), dtype=bool)
        groups = [(np.zeros(len(old), dtype=int), 0), (self.pdf.types, 1)]
        if self.site is not None:
            groups.append((self.site, 1 + len(self.pdf.labels)))
        for labels, offset in reversed(groups):
            sizes = np.bincount(labels)
            before = np.bincount(labels, weights=old)
            ids = labels[changed]
            after = before + np.bincount(ids, weights=delta * alive, minlength=len(sizes))
            grouped = slice(offset, offset + len(sizes))
            low = sizes * np.maximum(0.0, self.lower[grouped] - 1e-9) ** 2
            high = sizes * (self.upper[grouped] + 1e-9) ** 2
            excess = after - np.clip(after, low, high)
            for group in np.flatnonzero(excess):
                rows = np.flatnonzero(alive & (ids == group) & (delta * excess[group] > 0))
                order = rows[np.argsort(-abs(delta[rows]))]
                stop = np.searchsorted(np.cumsum(abs(delta[order])), abs(excess[group])) + 1
                alive[order[:stop]] = False
        return changed[~alive]

    def violation(self, frac):
        rms = self.rms(frac)
        failed = np.flatnonzero((rms < self.lower - 1e-9) | (rms > self.upper + 1e-9))
        if failed.size:
            return "rms_" + self.names[failed[0]]
        counts = self.cdf(frac)
        if np.any((counts > self.high) & self.mask):
            return "pair_counts"
        for key in self.shells:
            if not self.low[key] <= counts[key] <= self.high[key]:
                return "coordination"
        if any(row["ranks_outside_md"] for row in self.contacts.check(frac)):
            return "nearest_neighbors"
        return None

    def report(self, frac):
        counts = self.cdf(frac)
        a, b = self.pdf.pairs
        return dict(
            md_frames=self.count,
            reference_rms_A={
                key: dict(min=float(lo), max=float(hi), value=float(value))
                for key, lo, hi, value in zip(
                    self.names, self.lower, self.upper, self.rms(frac), strict=True
                )
            },
            pair_tail_end_A={
                f"{self.pdf.labels[i]}-{self.pdf.labels[j]}": float((end + 1) * self.pdf.dr)
                for (i, j), end in zip(zip(*self.pdf.pairs), self.end, strict=True)
            },
            first_shell_pairs=[
                dict(
                    pair=[self.pdf.labels[a[i]], self.pdf.labels[b[i]]],
                    upper_edge_A=(k + 1.5) * self.pdf.dr,
                    minimum=int(self.low[i, k]),
                    maximum=int(self.high[i, k]),
                    value=int(counts[i, k]),
                )
                for i, k in self.shells
            ],
            pair_excess_bins=int(np.sum((counts > self.high) & self.mask)),
        )
