"""Create and verify the project Conda environment without changing base."""

import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
ENV = ROOT / ".conda-env"
WINDOWS = os.name == "nt"
PYTHON = ENV / ("python.exe" if WINDOWS else "bin/python")
PACKAGES = ROOT / "conda-packages"
WIN_LOCK = ROOT / "windows-x64.txt"
FORGE = "https://conda.anaconda.org/conda-forge"
MAMBA = "micromamba-2.10.0-1.tar.bz2"
MAMBA_HASH = {
    "win-64": "5f16d17c6f363188752199f35792427e5cd3fb273490858213468969091064c9",
    "linux-64": "ac4e93e4e20c41525042e7c789efc6a3a615a954dfed52afebe83ddafe4199ad",
    "linux-aarch64": "e36cb66243374ea21d98a635e5ed697f270e0b0d4007972512bab2a10bad2174",
}


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--offline", type=Path, metavar="DIR", help="Use local Conda packages only")
    mode.add_argument("--check", action="store_true", help="Test without installing or downloading")
    parser.add_argument("--numba", action="store_true", help="Include the optional Numba backend")
    parser.add_argument("--nep", action="store_true", help="Include ASE and Calorine for CPU NEP")
    return parser.parse_args()


def locked_packages(spec):
    """Read an explicit conda-forge specification with SHA-256 hashes."""
    lines = [
        row.strip()
        for row in spec.read_text(encoding="utf-8-sig").splitlines()
        if row.strip() and not row.lstrip().startswith("#")
    ]
    if len(lines) < 2 or lines[0] != "@EXPLICIT":
        raise ValueError(f"Expected an @EXPLICIT Conda package list in {spec}")
    for line in lines[1:]:
        url, _, digest = line.partition("#")
        if not url.startswith(FORGE + "/") or not url.endswith((".conda", ".tar.bz2")):
            raise ValueError(f"Expected a conda-forge package URL: {url}")
        if len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
            raise ValueError(f"Missing SHA-256 for {url}")
        yield url, digest


def fetch(url, digest, cache=None):
    name = url.rsplit("/", 1)[-1]
    if cache is None:
        print(f"Downloading {name}", flush=True)
        with urlopen(url, timeout=120) as reply:
            data = reply.read()
    else:
        data = (cache / name).read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch for {name}")
    return data


def manager(tmp, cache):
    """Use the installed Conda first. Otherwise bootstrap an isolated Conda client."""
    requested = os.environ.get("MD_RMC_CONDA")
    if requested:
        if not Path(requested).is_file():
            raise FileNotFoundError(f"MD_RMC_CONDA does not exist: {requested}")
        return [str(Path(requested).resolve())]
    for path in (os.environ.get("CONDA_EXE"), shutil.which("conda.exe" if WINDOWS else "conda")):
        if path and Path(path).is_file():
            return [path]

    machine = platform.machine().lower()
    if WINDOWS:
        subdir = "win-64" if machine in ("amd64", "x86_64") else None
    else:
        subdir = {"x86_64": "linux-64", "aarch64": "linux-aarch64"}.get(machine)
    if subdir not in MAMBA_HASH or (not WINDOWS and sys.platform != "linux"):
        raise RuntimeError("Install Conda first for this platform.")
    data = fetch(f"{FORGE}/{subdir}/{MAMBA}", MAMBA_HASH[subdir], cache)
    member = "Library/bin/micromamba.exe" if WINDOWS else "bin/micromamba"
    binary = tmp / Path(member).name
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:bz2") as archive:
        binary.write_bytes(archive.extractfile(member).read())
    binary.chmod(0o755)
    return [str(binary), "--no-rc"]


def create(cache, env):
    # A short staging path avoids long, nested file URL cache paths on Windows.
    with TemporaryDirectory(prefix="mr") as folder:
        tmp = Path(folder)
        client = manager(tmp, cache)
        print(f"Creating Conda environment {ENV} with {client[0]}", flush=True)
        env["MAMBA_ROOT_PREFIX"] = str(tmp / "m")
        env["CONDA_NUMBER_CHANNEL_NOTICES"] = "0"
        if cache:
            env["CONDA_OFFLINE"] = "true"
            env["CONDA_PKGS_DIRS"] = str(tmp / "pkgs")
            lines = ["@EXPLICIT"]
            for url, digest in locked_packages(WIN_LOCK if WINDOWS else cache / "explicit.txt"):
                local = tmp / url.rsplit("/", 1)[-1]
                local.write_bytes(fetch(url, digest, cache))
                lines.append(local.as_uri() + "#" + digest)
            spec = tmp / "explicit.txt"
            spec.write_text("\n".join(lines) + "\n", encoding="ascii")
        else:
            spec = WIN_LOCK if WINDOWS else ROOT / "environment.yml"

        portable = "--no-rc" in client
        if not WINDOWS and not cache and not portable:
            cmd = ["env", "create", "--no-default-packages"]
        else:
            cmd = ["create"]
            if not portable:
                cmd += ["--no-default-packages", "--override-channels", "-c", "conda-forge"]
        if cache:
            cmd.append("--offline")
        subprocess.run(
            [*client, *cmd, "--yes", "--prefix", str(ENV), "--file", str(spec)],
            env=env,
            check=True,
            cwd=ROOT,
        )


def conda_versions():
    """Read the actual Conda records so optional wheels cannot replace the core libraries."""
    versions = {}
    for name in ("python", "numpy", "scipy", "pip"):
        for file in (ENV / "conda-meta").glob(f"{name}-*.json"):
            record = json.loads(file.read_text(encoding="utf-8"))
            if record.get("name") == name:
                versions[name] = record["version"]
                break
        else:
            raise RuntimeError(f"Missing Conda package record for {name} in {ENV}")
    return versions


def install(args):
    cache = args.offline.resolve() if args.offline else None
    if not cache and not args.check and PACKAGES.is_dir():
        cache = PACKAGES
    if cache and not cache.is_dir():
        raise FileNotFoundError(f"Missing package directory: {cache}")
    if ENV.is_symlink() or ENV.resolve() != ENV:
        raise RuntimeError("Use a project-local .conda-env directory, not a link or junction.")

    env = os.environ.copy()
    for key in ("PYTHONHOME", "PYTHONPATH", "VIRTUAL_ENV", "PIP_USER", "PIP_TARGET", "PIP_PREFIX"):
        env.pop(key, None)
    env.update(PYTHONUTF8="1", PYTHONNOUSERSITE="1", PIP_DISABLE_PIP_VERSION_CHECK="1")
    if not ENV.exists() and not args.check:
        create(cache, env.copy())
    if not (ENV / "conda-meta/history").is_file() or not PYTHON.is_file():
        raise RuntimeError("Missing or incomplete .conda-env. See INSTALL.md.")

    versions = conda_versions()
    folders = [ENV, ENV / "Library/bin", ENV / "Scripts"] if WINDOWS else [ENV / "bin"]
    env["PATH"] = os.pathsep.join([*map(str, folders), env.get("PATH", "")])
    env["CONDA_PREFIX"] = str(ENV)

    def run(*args):
        subprocess.run([str(PYTHON), "-X", "utf8", *args], check=True, cwd=ROOT, env=env)

    # Verify the interpreter before allowing any optional package installation.
    run(
        "-I",
        "-c",
        "import sys, pathlib; print('Conda Python',sys.version,sys.executable); "
        "sys.exit(pathlib.Path(sys.prefix).resolve() != pathlib.Path(sys.argv[1]) "
        "or sys.maxsize < 2**32 or sys.version_info < (3,10))",
        str(ENV),
    )
    if not args.check and (args.numba or args.nep):
        env["PIP_REQUIRE_VIRTUALENV"] = "false"
        options = ["--no-index", "--find-links", str(cache)] if cache else []
        options += [f"{name}=={versions[name]}" for name in ("numpy", "scipy")]
        if args.numba:
            options.append("numba")
        if not args.nep:
            options.append("--only-binary=:all:")
        if args.nep:
            options += ["ase", "calorine"]
        run("-m", "pip", "install", "--no-user", *options)

    run("-m", "pip", "check")
    run(
        "-I",
        "-c",
        "import numpy, scipy, sys; "
        "print('NumPy', numpy.__version__, 'SciPy', scipy.__version__); "
        "sys.exit([numpy.__version__, scipy.__version__] != sys.argv[1:])",
        versions["numpy"],
        versions["scipy"],
    )
    if args.nep:
        run(
            "-c",
            "from ase import Atoms; from calorine.calculators import CPUNEP; print('NEP imports OK')",
        )
    run("demo.py", "--check", "--engine", "numba" if args.numba else "python")
    print("Installation verified. Run run.bat or sh run.sh to save an example.")


if __name__ == "__main__":
    try:
        install(arguments())
    except (
        OSError,
        ValueError,
        RuntimeError,
        tarfile.TarError,
        subprocess.CalledProcessError,
    ) as exc:
        print(f"Installation failed: {exc}", file=sys.stderr)
        print("See INSTALL.md for diagnostics.", file=sys.stderr)
        sys.exit(1)
