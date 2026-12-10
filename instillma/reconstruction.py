"""Reconstruction of individual patient data with the Guyot algorithm, and its validation.

For each arm the reconstructed Kaplan-Meier curve is compared with the digitized points
(maximum absolute difference). For each trial a Cox model on the reconstructed data is
compared with the published hazard ratio.
"""
import math
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter

from .guyot import reconstruct_ipd

DIGITIZED = Path(__file__).resolve().parent.parent / "data" / "digitized"
Z = 1.959963984540054


def read_curve(name):
    a = np.loadtxt(DIGITIZED / name, delimiter=",", skiprows=1)
    return np.maximum(a[:, 0], 0.0), a[:, 1]


def reconstruct_trial(cfg):
    arms, qa = {}, {}
    for arm, a in cfg["arms"].items():
        t, s = read_curve(a["file"])
        ipd = reconstruct_ipd(t, s, a["risk_t"], a["risk_n"], a["events"])
        df = pd.DataFrame({"time": ipd[:, 0], "status": ipd[:, 1].astype(int)})
        km = KaplanMeierFitter().fit(df["time"], df["status"])
        fitted = km.survival_function_at_times(t).values
        qa[arm] = {"n": int(len(df)), "events": int(df["status"].sum()),
                   "events_reported": a["events"],
                   "max_abs_diff_vs_digitized": float(np.max(np.abs(fitted - s)))}
        arms[arm] = df
    return arms, qa


def cox_hr(arms):
    df = pd.concat([arms["instillation"].assign(arm=1), arms["control"].assign(arm=0)])
    df = df[df["time"] > 0]
    m = CoxPHFitter().fit(df, "time", "status", formula="arm")
    b, se = float(m.params_["arm"]), float(m.standard_errors_["arm"])
    return math.exp(b), [math.exp(b - Z * se), math.exp(b + Z * se)]
