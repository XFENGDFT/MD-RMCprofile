"""RMCProfile 6.7.9 static pair histograms. The native binary never moves atoms."""

import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import numpy as np

from structures import cell_parameters, vector_text


def find_executable(requested=None):
    if requested:
        candidates = [Path(requested)]
    else:
        home = Path(__file__).resolve().parent.parent / "software" / "RMCProfile_package"
        package = Path(os.environ.get("RMCPROFILE_DIR", home))
        candidates = [package / "exe" / name for name in ("rmcprofile.exe", "rmcprofile")]
        installed = shutil.which("rmcprofile")
        if installed:
            candidates.append(Path(installed))
    for item in candidates:
        if item.is_file() and item.suffix.lower() not in (".cmd", ".bat"):
            return item.resolve()
    raise FileNotFoundError("Set --rmcprofile to the 6.7.9 executable or use --engine python.")


def write_rmc6f(path, pdf, frac, tile=(1, 1, 1), mapping=None):
    """Keep the POSCAR site labels if uniquely known, otherwise use explicit P1."""
    tile = np.asarray(tile)
    cell = tile[:, None] * pdf.cell
    copies = int(np.prod(tile))
    if mapping is None:
        repeats = np.ones(3, int)
        sites = np.arange(1, pdf.n + 1)
        images = np.zeros((pdf.n, 3), int)
    else:
        repeats, sites, images = mapping
    lines = [
        "(Version 6f format configuration file)",
        "Metadata material: MD snapshot P1",
        f"Number of types of atoms: {len(pdf.labels)}",
        "Atom types present: " + " ".join(pdf.labels),
        "Number of each atom type: " + " ".join(map(str, copies * pdf.counts)),
        "Number of moves generated: 0",
        "Number of moves tried: 0",
        "Number of moves accepted: 0",
        "Number of prior configuration saves: 0",
        f"Number of atoms: {copies * pdf.n}",
        "Supercell dimensions: " + " ".join(map(str, tile * repeats)),
        f"Number density (Ang^-3): {pdf.density:.15g}",
        "Cell (Ang/deg): " + vector_text(cell_parameters(cell)),
        "Lattice vectors (Ang):",
        *[vector_text(row) for row in cell],
        "Atoms:",
    ]
    with path.open("w", encoding="ascii") as out:
        out.write("\n".join(lines) + "\n")
        serial = 0
        for t, label in enumerate(pdf.labels):
            indices = np.flatnonzero(pdf.types == t)
            for offset in np.ndindex(*tile):
                shift = offset * repeats
                for i, position in zip(indices, (frac[indices] + offset) / tile):
                    serial += 1
                    image = " ".join(map(str, images[i] + shift))
                    out.write(
                        f"{serial} {label} [{t + 1}] {vector_text(position)} {sites[i]} {image}\n"
                    )


def write_control(folder, pdf, spectrum):
    # Native G(r) is only a carrier for calculating g_ab. The fitting objective
    # uses the original observed grid and the independently applied Q window.
    r = pdf.r[pdf.r <= spectrum.r[-1] + 1e-10]
    # Simulation has no experimental data. Use the uniform-density baseline
    # solely as the static control file required by the native executable.
    if spectrum.obs is None:
        obs = -4 * np.pi * pdf.density * r
    else:
        obs = np.interp(r, spectrum.r, spectrum.obs, left=0.0)
    np.savetxt(
        folder / "static.gr",
        np.column_stack((r, obs)),
        fmt="%.16g",
        header=f"{len(r)}\nStatic partials only",
        comments="",
    )
    control = f"""TITLE :: static
NUMBER_DENSITY :: {pdf.density:.15g} Angstrom^(-3)
ATOMS :: {" ".join(pdf.labels)}
MINIMUM_DISTANCES :: {"0 " * len(pdf.coefficients)}Angstrom
MAXIMUM_MOVES :: {"0 " * len(pdf.labels)}Angstrom
R_SPACING :: {pdf.dr:.12g} Angstrom
PRINT_PERIOD :: 10000
TIME_LIMIT :: 0.0001 MINUTES
SAVE_PERIOD :: 2 MINUTES
ITERATION_LIMIT :: 1
INPUT_CONFIGURATION_FORMAT :: rmc6f
SAVE_CONFIGURATION_FORMAT :: rmc6f
NEUTRON_REAL_SPACE_DATA :: 1
  > FILENAME :: static.gr
  > DATA_TYPE :: G(r)P
  > FIT_TYPE :: G(r)P
  > START_POINT :: {np.searchsorted(r, spectrum.r[0]) + 1}
  > END_POINT :: {len(r)}
  > NEUTRON_COEFFICIENTS :: {vector_text(pdf.coefficients)}
  > WEIGHT :: 1.0
  > NO_FITTED_OFFSET
FLAGS ::
  > NO_MOVEOUT
  > NO_SAVE_CONFIGURATIONS
  > NO_RESOLUTION_CONVOLUTION
END ::
"""
    (folder / "static.dat").write_text(control, encoding="ascii")


def read_histogram(path, pdf):
    a, b = pdf.pairs
    with path.open(encoding="ascii") as stream:
        names = [
            s.strip().replace(" ", "").lower()
            for s in stream.readline().strip().rstrip(",").split(",")
        ]
        expected = [f"{pdf.labels[i]}-{pdf.labels[j]}".lower() for i, j in zip(a, b)]
        if names[1:] != expected:
            raise RuntimeError(f"Unexpected native pair order {names}. Expected {expected}.")
        data = np.loadtxt(stream, delimiter=",", usecols=range(len(a) + 1), max_rows=pdf.size)
    if (
        data.shape != (pdf.size, len(a) + 1)
        or not np.isfinite(data).all()
        or not np.allclose(data[:, 0], pdf.r, atol=5.1e-6, rtol=0)
    ):
        raise RuntimeError("Native partials have an incomplete or incompatible r grid.")
    # Undo g_ab normalization. Repeated images do not add degrees of freedom.
    norm = pdf.counts[a] * pdf.counts[b] / (pdf.volume * (1 + (a == b).astype(int)))
    counts = data[:, 1:].T * pdf.shell * norm[:, None]
    if np.min(counts) < -1e-6 or np.max(np.abs(counts - np.rint(counts))) > 2e-5:
        raise RuntimeError("Native partials do not reconstruct integer periodic pair counts.")
    return np.rint(counts).astype(np.int64)


def native_histogram(pdf, spectrum, frac, executable, log):
    binary = executable.parent
    path = [binary, binary / "cygwin_libs", binary / "cuda_lib"]
    env = dict(
        os.environ,
        RMCPROFILE_DIR=str(binary.parent),
        PATH=os.pathsep.join([*map(str, path), os.environ["PATH"]]),
    )
    env.setdefault("OMP_NUM_THREADS", "8")
    with tempfile.TemporaryDirectory(prefix="rmc_") as temporary:
        folder = Path(temporary)
        write_rmc6f(folder / "static.rmc6f", pdf, frac, pdf.tile)
        write_control(folder, pdf, spectrum)
        with log.open("wb") as out:
            run = subprocess.run(
                [executable, "static"],
                cwd=folder,
                env=env,
                input=b"",
                stdout=out,
                stderr=subprocess.STDOUT,
            )
        output = log.read_text(errors="replace")
        if (
            run.returncode
            or "Total time taken by program" not in output
            or not re.search(r"Moves accepted\s*::\s*0\b", output)
        ):
            raise RuntimeError(f"RMCProfile failed the static calculation. See {log}.")
        return read_histogram(folder / "static_PDFpartials.csv", pdf)
