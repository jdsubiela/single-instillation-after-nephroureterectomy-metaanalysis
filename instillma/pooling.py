"""Inverse-variance random-effects pooling of log hazard ratios.

DerSimonian-Laird between-trial variance, modified Hartung-Knapp confidence interval
(t distribution with k - 1 degrees of freedom; standard error bounded below by the
conventional random-effects standard error) and 95% prediction interval (t, k - 2 df).
"""
import math

import numpy as np
from scipy.stats import chi2, norm, t as student_t

Z = norm.ppf(0.975)


def log_hr(est, lo, hi, level=0.95):
    """Hazard ratio with confidence interval -> (log HR, standard error)."""
    z = norm.ppf(0.5 + level / 2)
    return math.log(est), (math.log(hi) - math.log(lo)) / (2 * z)


def tau2_dl(y, v):
    w = 1 / v
    ybar = np.sum(w * y) / np.sum(w)
    q = float(np.sum(w * (y - ybar) ** 2))
    c = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    return (max(0.0, (q - (len(y) - 1)) / c) if c > 0 else 0.0), q


def random_effects(y, se, ci="HK"):
    """Pool log hazard ratios. ci = 'HK' (modified Hartung-Knapp) or 'Wald'."""
    y = np.asarray(y, float)
    v = np.asarray(se, float) ** 2
    k = len(y)
    tau2, q = tau2_dl(y, v)
    w = 1 / (v + tau2)
    sw = float(np.sum(w))
    est = float(np.sum(w * y) / sw)
    se_re = math.sqrt(1 / sw)

    if ci == "HK" and k > 1:
        se_hk = math.sqrt(float(np.sum(w * (y - est) ** 2)) / ((k - 1) * sw))
        se_out = max(se_hk, se_re)
        crit = float(student_t.ppf(0.975, k - 1))
        p = 2 * float(student_t.sf(abs(est / se_out), k - 1))
    else:
        se_out, crit = se_re, Z
        p = 2 * float(norm.sf(abs(est / se_out)))

    pi = None
    if k >= 3:
        half = float(student_t.ppf(0.975, k - 2)) * math.sqrt(tau2 + se_out ** 2)
        pi = [math.exp(est - half), math.exp(est + half)]

    df = k - 1
    return {
        "k": k,
        "hr": math.exp(est),
        "ci": [math.exp(est - crit * se_out), math.exp(est + crit * se_out)],
        "p": p,
        "prediction_interval": pi,
        "tau2": tau2,
        "Q": q,
        "p_Q": float(chi2.sf(q, df)) if df > 0 else None,
        "I2": max(0.0, (q - df) / q) * 100 if q > 0 else 0.0,
        "weights_pct": [100 * float(x) / sw for x in w],
    }
