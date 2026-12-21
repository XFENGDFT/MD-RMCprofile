"""Install MD-RMCprofile into the project-local .venv. Uses only the standard library."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
ENV = ROOT / ".venv"
PYTHON = ENV / ("Scripts/python.exe" if os.name == "nt" else "bin/python")


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--offline", type=Path, metavar="DIR", help="Use only wheels in DIR")
    mode.add_argument(
        "--check", action="store_true", help="Test an existing install without pip installs"
    )
    parser.add_argument("--numba", action="store_true", help="Include the optional Numba backend")
    parser.add_argument("--nep", action="store_true", help="Include ASE and Calorine for CPU NEP")
    return parser.parse_args()


def command(python, *args):
    env = os.environ.copy()
    for key in ("PYTHONHOME", "PYTHONPATH", "PIP_USER", "PIP_TARGET", "PIP_PREFIX"):
        env.pop(key, None)
    env.update(PIP_REQUIRE_VIRTUALENV="true", PIP_DISABLE_PIP_VERSION_CHECK="1", PYTHONUTF8="1")
    subprocess.run([str(python), *args], check=True, cwd=ROOT, env=env)


def install(args):
    if sys.version_info < (3, 10) or sys.maxsize <= 2**32:
        raise RuntimeError("Use 64-bit Python 3.10 or newer.")
    wheels = args.offline.resolve() if args.offline else None
    bundled = (
        os.name == "nt"
        and wheels is None
        and not args.check
        and (ROOT / "wheelhouse/python.3.13.17.nupkg").is_file()
    )
    if bundled:
        if args.numba or args.nep:
            raise RuntimeError(
                "The Windows offline bundle includes only the base packages. See INSTALL.md."
            )
        wheels = ROOT / "wheelhouse"
    if wheels and not wheels.is_dir():
        raise FileNotFoundError(f"Missing wheel directory: {wheels}")
    if ENV.is_symlink():
        raise RuntimeError("Use a project-local .venv directory, not a symbolic link.")
    if not ENV.exists() and not args.check:
        print(f"Creating {ENV} with {sys.executable}", flush=True)
        command(sys.executable, "-m", "venv", str(ENV))
    if not (ENV / "pyvenv.cfg").is_file() or not PYTHON.is_file():
        raise RuntimeError("Missing or incomplete .venv. Install in a fresh project directory.")

    # Isolated mode ignores PYTHONUTF8. Keep non-ASCII paths readable in redirected logs.
    command(
        PYTHON, "-I", "-X", "utf8", "-c", "import sys; print('Python', sys.version, sys.executable)"
    )
    if not args.check:
        pip = ["-m", "pip", "install"]
        if wheels:
            pip += ["--no-index", "--find-links", str(wheels)]
        deps = (
            ["--require-hashes", "-r", "windows-x64.txt"] if bundled else ["-r", "requirements.txt"]
        )
        if args.numba:
            deps.append("numba")
        if args.nep:
            deps += ["ase", "calorine"]
        if not args.nep:
            pip.append("--only-binary=:all:")
        command(PYTHON, *pip, *deps)

    command(PYTHON, "-m", "pip", "check")
    command(
        PYTHON,
        "-c",
        "import numpy, scipy; print('NumPy', numpy.__version__, 'SciPy', scipy.__version__)",
    )
    if args.nep:
        command(
            PYTHON,
            "-c",
            "from ase import Atoms; from calorine.calculators import CPUNEP; print('NEP imports OK')",
        )
    command(PYTHON, "demo.py", "--check", "--engine", "numba" if args.numba else "python")
    print("Installation verified. Run run.bat or ./run.sh to save an example.")


if __name__ == "__main__":
    try:
        install(arguments())
    except (OSError, RuntimeError, subprocess.CalledProcessError) as exc:
        print(f"Installation failed: {exc}", file=sys.stderr)
        print(
            "See INSTALL.md for diagnostics. Existing project data were preserved.", file=sys.stderr
        )
        sys.exit(1)
