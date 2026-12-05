"""Pytest bootstrap: make ``import fasta2genbank`` work from a source checkout.

``pyproject.toml`` sets ``pythonpath = ["."]`` (pytest >= 7). This file is the
equivalent for older pytest versions: because it lives in the project root,
pytest puts that directory on ``sys.path`` before collecting ``tests/``. It
makes bare ``pytest`` work, not only ``python -m pytest``.
"""
