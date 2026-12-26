#!/usr/bin/env python3
"""Shared toy-model parameters, loaded from the canonical params.json.

`params.json` is also readable from Typst via `json("ut/params.json")`.
"""

import json
from pathlib import Path

import numpy as np

_PARAMS_PATH = Path(__file__).with_name("params.json")
_DATA = json.loads(_PARAMS_PATH.read_text())

# Public parameters (same names as the JSON keys where convenient).
Δt = float(_DATA["dt"])
K = float(_DATA["K"])
a0 = float(_DATA["a0"])
θ0 = float(_DATA["theta0"])
mean_radius = float(_DATA["mean_radius"])
selected_alpha_deg = float(_DATA["selected_alpha_deg"])
N_MC = int(_DATA["n_mc"])
N_locus = int(_DATA["n_locus"])
seed = int(_DATA["seed"])

# State order is (a, theta).
P_k = np.array(_DATA["P_k"], dtype=float)

# Mean perturbation of the selected point from linear_step.py, state order (a, theta).
selected_alpha = np.deg2rad(selected_alpha_deg)
m_state = mean_radius * np.array(
    [np.cos(selected_alpha), np.sin(selected_alpha)], dtype=float
)
