"""Analyses on the pooled reconstructed individual patient data.

Kaplan-Meier estimates by arm with Greenwood (log-log) intervals, restricted mean time free
of bladder recurrence with its variance from the Greenwood formula, numbers at risk, and the
timing of recurrences in the control arms.
"""
import math

import numpy as np
from lifelines import KaplanMeierFitter

Z = 1.959963984540054


def km_summary(df, at, risk_times):
    km = KaplanMeierFitter().fit(df["time"], df["status"])
    s = float(km.survival_function_at_times(at).iloc[0])
    ci = km.confidence_interval_
    idx = ci.index[ci.index <= at].max()
    return {"survival": s, "ci": [float(ci.loc[idx].iloc[0]), float(ci.loc[idx].iloc[1])],
            "n": int(len(df)), "numbers_at_risk": [int((df["time"] >= q).sum()) for q in risk_times],
            "curve": {"time": [float(x) for x in km.timeline if x <= at],
                      "survival": [float(x) for x, t in zip(km.survival_function_.iloc[:, 0],
                                                            km.timeline) if t <= at]}}


def rmst(time, status, tau):
    """Restricted mean survival time up to tau with its standard error."""
    time, status = np.asarray(time, float), np.asarray(status, int)
    km = KaplanMeierFitter().fit(time, status)
    t = km.timeline
    s = km.survival_function_.iloc[:, 0].values
    d = np.array([((time == x) & (status == 1)).sum() for x in t])
    n = np.array([(time >= x).sum() for x in t])
    inside = t <= tau
    grid = np.concatenate([[0.0], t[inside], [tau]])
    surv = np.concatenate([[1.0], s[inside]])
    area = float(np.sum(surv * np.diff(grid)))
    var = 0.0
    for j, (tj, dj, nj) in enumerate(zip(t, d, n)):
        if tj > tau or dj == 0 or nj <= dj:
            continue
        seg = np.concatenate([[tj], t[(t > tj) & inside], [tau]])
        sseg = np.concatenate([[s[j]], s[(t > tj) & inside]])
        var += float(np.sum(sseg * np.diff(seg))) ** 2 * dj / (nj * (nj - dj))
    return area, math.sqrt(max(var, 0.0))


def rmst_difference(inst, ctrl, tau):
    a1, se1 = rmst(inst["time"], inst["status"], tau)
    a0, se0 = rmst(ctrl["time"], ctrl["status"], tau)
    d, se = a1 - a0, math.sqrt(se1 ** 2 + se0 ** 2)
    p = 2 * (1 - 0.5 * (1 + math.erf(abs(d / se) / math.sqrt(2))))
    return {"tau": tau, "instillation": a1, "control": a0, "difference": d,
            "ci": [d - Z * se, d + Z * se], "p": p}


def share_of_risk_by(df, horizon, cutoffs):
    """Share of the Kaplan-Meier cumulative risk at `horizon` already reached at each cutoff."""
    km = KaplanMeierFitter().fit(df["time"], df["status"])
    risk = lambda q: 1 - float(km.survival_function_at_times(q).iloc[0])
    return {str(c): risk(c) / risk(horizon) for c in cutoffs}
