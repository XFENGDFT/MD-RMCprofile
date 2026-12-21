"""Optional multi-core pair counting. No fast-math reassociation at bin edges."""

import numpy as np

from numba import get_num_threads, njit, prange


@njit(parallel=True)
def _counts(frac, cell, bound, types, pair_index, dr, size, workers):
    n = len(frac)
    pairs = len(pair_index) * (len(pair_index) + 1) // 2
    chunks = np.zeros((workers, pairs, size + 1), dtype=np.int64)
    for worker in prange(workers):
        for i in range(worker, n - 1, workers):
            for j in range(i + 1, n):
                x = frac[i, 0] - frac[j, 0]
                y = frac[i, 1] - frac[j, 1]
                z = frac[i, 2] - frac[j, 2]
                x -= np.rint(x)
                y -= np.rint(y)
                z -= np.rint(z)
                if abs(x) >= bound[0] or abs(y) >= bound[1] or abs(z) >= bound[2]:
                    continue
                # A cutoff below each face height permits at most two images
                # per fractional component, including in a triclinic cell.
                pair = pair_index[types[i], types[j]]
                for a in range(1 + int(abs(x) > 1 - bound[0])):
                    u = x if a == 0 else x - np.copysign(1.0, x)
                    for b in range(1 + int(abs(y) > 1 - bound[1])):
                        v = y if b == 0 else y - np.copysign(1.0, y)
                        for c in range(1 + int(abs(z) > 1 - bound[2])):
                            w = z if c == 0 else z - np.copysign(1.0, z)
                            dx = u * cell[0, 0] + v * cell[1, 0] + w * cell[2, 0]
                            dy = u * cell[0, 1] + v * cell[1, 1] + w * cell[2, 1]
                            dz = u * cell[0, 2] + v * cell[1, 2] + w * cell[2, 2]
                            k = int(np.sqrt(dx * dx + dy * dy + dz * dz) / dr + 0.5)
                            if k <= size:
                                chunks[worker, pair, k] += 1
    return chunks


def histogram(pdf, frac):
    workers = min(pdf.n, get_num_threads())
    hist = _counts(
        frac, pdf.cell, pdf.bounds, pdf.types, pdf.pair_index, pdf.dr, pdf.size, workers
    ).sum(axis=0)
    if hist[:, 0].any():
        raise ValueError("An atom pair lies in the unresolved r=0 bin.")
    return np.ascontiguousarray(hist[:, 1:])
