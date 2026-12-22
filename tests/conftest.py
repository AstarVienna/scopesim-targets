# -*- coding: utf-8 -*-
"""Pytest global setup."""

import numpy as np
import pytest

import scopesim_targets  # neccessary to have yaml represenations registered


@pytest.fixture
def spectrum_file(tmp_path):
    """Text file with a sloped spectrum, in Angstrom and FLAM."""
    path = tmp_path / "my_sed.dat"
    waves = np.linspace(10000, 20000, 1001)
    np.savetxt(path, np.column_stack((waves, waves * 1e-18)))
    return path
