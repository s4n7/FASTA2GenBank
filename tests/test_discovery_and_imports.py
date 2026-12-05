"""Regression tests for package import and test-discovery errors.

Before the fix, bare ``pytest`` (and ``pytest`` run from any other directory)
failed during collection with ``ModuleNotFoundError: No module named
'fasta2genbank'``; only ``python -m pytest`` worked because ``-m`` puts the
current directory on ``sys.path``.
"""

from __future__ import annotations

import importlib
import pkgutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def test_every_package_module_imports():
    import fasta2genbank

    names = [m.name for m in pkgutil.iter_modules(fasta2genbank.__path__)]
    assert names, "package has no modules"
    for name in names:
        importlib.import_module(f"fasta2genbank.{name}")


def test_all_exports_resolve():
    import fasta2genbank

    for name in fasta2genbank.__all__:
        importlib.import_module(f"fasta2genbank.{name}")


def test_collection_works_without_python_dash_m_from_another_directory(tmp_path):
    """Collect the suite in a clean interpreter whose cwd is NOT the project.

    ``-I`` (isolated mode) removes the current directory and PYTHON* variables
    from ``sys.path``, so the package can only be found through the project's
    own pytest configuration.
    """
    code = (
        "import sys, pytest; "
        f"sys.exit(pytest.main(['--collect-only', '-q', '-p', 'no:cacheprovider', {str(ROOT / 'tests')!r}]))"
    )
    result = subprocess.run(
        [sys.executable, "-I", "-c", code],
        cwd=tmp_path, capture_output=True, text=True, timeout=180,
    )
    output = result.stdout + result.stderr
    assert result.returncode == 0, output
    assert "ModuleNotFoundError" not in output
    assert "tests collected" in output or "test collected" in output, output


def test_pytest_config_declares_test_path_and_import_path():
    tomllib = pytest.importorskip("tomllib", reason="tomllib needs Python 3.11+")
    config = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    pytest_cfg = config["tool"]["pytest"]["ini_options"]
    assert pytest_cfg["testpaths"] == ["tests"]
    assert "." in pytest_cfg["pythonpath"]


def test_root_conftest_exists_for_older_pytest():
    assert (ROOT / "conftest.py").is_file()
