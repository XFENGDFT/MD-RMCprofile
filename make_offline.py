"""Build a Windows x64 offline ZIP on any computer with Python 3.10+."""

import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path
import re
from urllib.request import urlopen
from zipfile import ZIP_DEFLATED, ZipFile

ROOT = Path(__file__).resolve().parent
# Ship only known files. Never collect trajectory data or a developer's environment.
FILES = """
README.md INSTALL.md GUIDE.md .gitignore .gitattributes requirements.txt windows-x64.txt
install.bat install.sh install.py run.bat run.sh demo.py make_offline.py
md_rmc.py adaptive.py fast_pairs.py guards.py lattice.py nep_guard.py pdf_model.py
rmc_native.py simulation.py structures.py test_md_rmc.py test_automatic.py test_tasks.py
""".split()


def dependencies(cache):
    installer = (ROOT / "install.bat").read_text(encoding="ascii")
    name = re.search(r'PACKAGE=(python\.[0-9.]+\.nupkg)"', installer)[1]
    digest = re.search(r'DIGEST=([a-f0-9]{64})"', installer)[1]
    version = name.removeprefix("python.").removesuffix(".nupkg")
    yield name, digest, f"https://api.nuget.org/v3-flatcontainer/python/{version}/{name}"

    for line in (ROOT / "windows-x64.txt").read_text(encoding="ascii").splitlines():
        if not line or line.startswith("#"):
            continue
        spec, digest = line.split(" --hash=sha256:")
        package, version = spec.split("==")
        name = f"{package}-{version}-cp313-cp313-win_amd64.whl"
        url = None
        if cache is None:
            with urlopen(f"https://pypi.org/pypi/{package}/{version}/json", timeout=60) as reply:
                files = json.load(reply)["urls"]
            url = next(item["url"] for item in files if item["filename"] == name)
            if not url.startswith("https://files.pythonhosted.org/"):
                raise ValueError(f"Unexpected download host for {name}")
        yield name, digest, url


def build(output, cache=None):
    if output.exists():
        raise FileExistsError(f"Choose a new ZIP name: {output}")
    with BytesIO() as archive:
        with ZipFile(archive, "w", compression=ZIP_DEFLATED) as dest:
            for name in FILES:
                dest.write(ROOT / name, "MD-RMCprofile/" + name)
            for name, digest, url in dependencies(cache):
                print(f"Checking {name}", flush=True)
                if cache is None:
                    with urlopen(url, timeout=120) as reply:
                        data = reply.read()
                else:
                    data = (cache / name).read_bytes()
                if hashlib.sha256(data).hexdigest() != digest:
                    raise ValueError(f"SHA-256 mismatch for {name}")
                dest.writestr("MD-RMCprofile/wheelhouse/" + name, data)
        with ZipFile(archive) as check:
            if len(check.namelist()) != len(FILES) + 3 or check.testzip() is not None:
                raise ValueError("Incomplete archive")
        # Create the verified ZIP in its destination so it inherits the folder's permissions.
        with output.open("xb") as stream:
            stream.write(archive.getbuffer())
    print(hashlib.sha256(output.read_bytes()).hexdigest(), output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache", type=Path, help="Read all three packages locally, without network access"
    )
    parser.add_argument("--out", type=Path, default=Path("MD-RMCprofile-Windows-x64.zip"))
    args = parser.parse_args()
    try:
        build(args.out, args.cache)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
