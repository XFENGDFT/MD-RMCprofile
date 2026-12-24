"""Conda installer safety checks. No network or real package installation required."""

from argparse import Namespace
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import install


class CondaSetup(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.prefix = self.root / ".conda-env"
        self.python = self.prefix / ("python.exe" if install.WINDOWS else "bin/python")
        paths = patch.multiple(install, ROOT=self.root, ENV=self.prefix, PYTHON=self.python)
        paths.start()
        self.addCleanup(paths.stop)
        self.args = Namespace(check=True, offline=None, numba=False, nep=False)

    def test_check_never_creates_an_environment_or_uses_an_old_venv(self):
        (self.root / ".venv").mkdir()
        with patch.object(install, "create") as create, self.assertRaises(RuntimeError):
            install.install(self.args)
        create.assert_not_called()
        self.assertFalse(self.prefix.exists())

    def test_incomplete_environment_is_not_replaced(self):
        self.prefix.mkdir()
        marker = self.prefix / "existing.txt"
        marker.write_text("keep")
        self.args.check = False
        with patch.object(install, "create") as create, self.assertRaises(RuntimeError):
            install.install(self.args)
        create.assert_not_called()
        self.assertEqual(marker.read_text(), "keep")

    def test_optional_packages_keep_conda_versions(self):
        meta = self.prefix / "conda-meta"
        meta.mkdir(parents=True)
        (meta / "history").touch()
        self.python.parent.mkdir(exist_ok=True)
        self.python.touch()
        for name in ("python", "pip", "numpy", "scipy"):
            (meta / f"{name}-1.2.3-test.json").write_text(
                json.dumps({"name": name, "version": "1.2.3"})
            )
        self.args.check = False
        self.args.numba = True
        with patch("install.subprocess.run") as run, patch("builtins.print"):
            install.install(self.args)
        commands = [call.args[0] for call in run.call_args_list]
        self.assertTrue(all(command[0] == str(self.python) for command in commands))
        pip = next(command for command in commands if "install" in command)
        self.assertTrue({"numpy==1.2.3", "scipy==1.2.3", "numba", "--no-user"} <= set(pip))

    def test_offline_hash_mismatch_stops_before_creation(self):
        package = self.root / "python.conda"
        package.write_bytes(b"damaged")
        spec = self.root / "explicit.txt"
        digest = hashlib.sha256(b"original").hexdigest()
        spec.write_text(f"@EXPLICIT\n{install.FORGE}/win-64/python.conda#{digest}\n")
        with (
            patch.object(install, "WIN_LOCK", spec),
            patch.object(install, "manager", return_value=["conda"]),
            patch("builtins.print"),
            patch("install.urlopen") as network,
            patch("install.subprocess.run") as run,
            self.assertRaisesRegex(ValueError, "SHA-256 mismatch"),
        ):
            install.create(self.root, {})
        network.assert_not_called()
        run.assert_not_called()
        self.assertFalse(self.prefix.exists())

    def test_windows_lock_contains_a_single_core_stack(self):
        files = [
            url.rsplit("/", 1)[-1] for url, digest in install.locked_packages(install.WIN_LOCK)
        ]
        self.assertEqual(len(files), len(set(files)))
        for package in ("python", "pip", "numpy", "scipy"):
            self.assertEqual(sum(name.startswith(package + "-") for name in files), 1)
