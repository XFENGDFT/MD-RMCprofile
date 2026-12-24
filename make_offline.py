"""Build a Windows x64 Conda offline ZIP with Python 3.10+."""

import argparse
import hashlib
from io import BytesIO
from pathlib import Path
import re
from zipfile import ZIP_STORED, ZipFile

from install import FORGE, MAMBA, MAMBA_HASH, ROOT, WIN_LOCK, fetch, locked_packages

# Ship only known files. Never collect trajectory data or a developer's environment.
FILES = """
README.md INSTALL.md GUIDE.md .gitignore .gitattributes requirements.txt windows-x64.txt
environment.yml install.bat install.sh install.py run.bat run.sh demo.py make_offline.py
md_rmc.py adaptive.py fast_pairs.py guards.py lattice.py nep_guard.py pdf_model.py
rmc_native.py simulation.py structures.py test_md_rmc.py test_automatic.py test_tasks.py test_install.py
""".split()


def dependencies():
    installer = (ROOT / "install.bat").read_text(encoding="ascii")
    name = re.search(r'PACKAGE=(python\.[0-9.]+\.nupkg)"', installer)[1]
    digest = re.search(r'DIGEST=([a-f0-9]{64})"', installer)[1]
    version = name.removeprefix("python.").removesuffix(".nupkg")
    yield f"https://api.nuget.org/v3-flatcontainer/python/{version}/{name}", digest
    yield f"{FORGE}/win-64/{MAMBA}", MAMBA_HASH["win-64"]
    yield from locked_packages(WIN_LOCK)


def build(output, cache=None):
    if output.exists():
        raise FileExistsError(f"Choose a new ZIP name: {output}")
    packages = list(dependencies())
    with BytesIO() as archive:
        with ZipFile(archive, "w", compression=ZIP_STORED) as dest:
            for name in FILES:
                dest.write(ROOT / name, "MD-RMCprofile/" + name)
            for url, digest in packages:
                name = url.rsplit("/", 1)[-1]
                data = fetch(url, digest, cache)
                print(f"Verified {name}", flush=True)
                dest.writestr("MD-RMCprofile/conda-packages/" + name, data)
        with ZipFile(archive) as check:
            if len(check.namelist()) != len(FILES) + len(packages) or check.testzip() is not None:
                raise ValueError("Incomplete archive")
        # Create the verified ZIP in its destination so it inherits the folder's permissions.
        with output.open("xb") as stream:
            stream.write(archive.getbuffer())
    print(hashlib.sha256(output.read_bytes()).hexdigest(), output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache", type=Path, help="Read all packages locally without network access"
    )
    parser.add_argument("--out", type=Path, default=Path("MD-RMCprofile-Windows-x64-Conda.zip"))
    args = parser.parse_args()
    try:
        build(args.out, args.cache)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
