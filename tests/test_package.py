"""Smoke tests: the package is installed and importable."""

import re

import arctic_proj


def test_package_exposes_version() -> None:
    assert re.fullmatch(r"\d+\.\d+\.\d+", arctic_proj.__version__)
