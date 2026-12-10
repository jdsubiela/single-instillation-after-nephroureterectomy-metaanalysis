"""
Native Python port of the Guyot et al. (2012) iterative KM (iKM) algorithm for
reconstructing individual patient data (IPD) from a digitized Kaplan-Meier curve
plus a numbers-at-risk table. Faithful 1:1 port of the published R algorithm.

Reference: Guyot P, Ades AE, Ouwens MJN, Welton NJ. BMC Med Res Methodol. 2012;12:9.
No R dependency.
"""
import numpy as np


def reconstruct_ipd(t_S, S, t_risk, n_risk, tot_events=None):
    """
    t_S, S      : digitized curve (time, survival 0-1), sorted by time, S<=1 non-increasing.
    t_risk      : time points of the numbers-at-risk table.
    n_risk      : numbers at risk at each t_risk.
    tot_events  : total events in the arm if reported, else None.
    Returns (N,2) array of [time, status]  (status 1=event, 0=censored).
    """
    t_S = np.asarray(t_S, float)
    S = np.asarray(S, float)
    t_risk = np.asarray(t_risk, float)
    n_risk = np.array(n_risk, float)          # mutable copy (algorithm clamps it)
    n = len(t_S)
    n_int = len(n_risk)

    # lower[i]/upper[i]: first/last clicked index inside at-risk interval i (0-based)
    lower = np.zeros(n_int, dtype=int)
    upper = np.zeros(n_int, dtype=int)
    for i in range(n_int):
        lower[i] = int(np.searchsorted(t_S, t_risk[i], side="left"))
        if i < n_int - 1:
            upper[i] = int(np.searchsorted(t_S, t_risk[i + 1], side="left")) - 1
        else:
            upper[i] = n - 1
    lower = np.clip(lower, 0, n - 1)
    upper = np.clip(upper, 0, n - 1)

    n_censor = np.zeros(n_int)
    n_hat = np.zeros(n + 1); n_hat[:] = n_risk[0] + 1
    cen = np.zeros(n)
    d = np.zeros(n)
    KM_hat = np.ones(n)
    last_i = np.zeros(n_int, dtype=int); last_i[:] = lower[0]
    sumdL = 0

    def _spread_censor(lo_idx, hi_pt_idx, m):
        """m censored times spread uniformly between t_S[lo_idx] and t_S[hi_pt_idx]."""
        if m <= 0:
            return np.zeros(hi_pt_idx - lo_idx)  # counts per bin
        cen_t = t_S[lo_idx] + np.arange(1, m + 1) * \
            (t_S[hi_pt_idx] - t_S[lo_idx]) / (m + 1)
        edges = t_S[lo_idx:hi_pt_idx + 1]
        counts, _ = np.histogram(cen_t, bins=edges)
        return counts

    # ---------- intervals 0..(n_int-2) ----------
    if n_int > 1:
        for i in range(n_int - 1):
            if KM_hat[lower[i]] != 0:
                n_censor[i] = round(n_risk[i] * S[lower[i + 1]] / KM_hat[lower[i]] - n_risk[i + 1])
            else:
                n_censor[i] = 0
            guard = 0
            while True:
                guard += 1
                if guard > 10000:
                    break
                if n_censor[i] <= 0:
                    cen[lower[i]:upper[i] + 1] = 0
                    n_censor[i] = 0
                else:
                    counts = _spread_censor(lower[i], lower[i + 1], int(n_censor[i]))
                    cen[lower[i]:upper[i] + 1] = 0
                    cen[lower[i]:lower[i + 1]] = counts
                n_hat[lower[i]] = n_risk[i]
                last = last_i[i]
                for k in range(lower[i], upper[i] + 1):
                    if i == 0 and k == lower[i]:
                        d[k] = 0
                        KM_hat[k] = 1.0
                    else:
                        d[k] = round(n_hat[k] * (1 - (S[k] / KM_hat[last])))
                    KM_hat[k] = KM_hat[last] * (1 - (d[k] / n_hat[k])) if n_hat[k] > 0 else KM_hat[last]
                    n_hat[k + 1] = n_hat[k] - d[k] - cen[k]
                    if d[k] != 0:
                        last = k
                cond = (n_hat[lower[i + 1]] > n_risk[i + 1]) or \
                       ((n_hat[lower[i + 1]] < n_risk[i + 1]) and (n_censor[i] > 0))
                if cond:
                    n_censor[i] = n_censor[i] + (n_hat[lower[i + 1]] - n_risk[i + 1])
                else:
                    break
            if n_hat[lower[i + 1]] < n_risk[i + 1]:
                n_risk[i + 1] = n_hat[lower[i + 1]]
            last_i[i + 1] = last

    # ---------- last interval ----------
    ni = n_int - 1
    if n_int > 1:
        rng_pts = (t_S[upper[ni]] - t_S[lower[ni]])
        span = (t_S[lower[ni]] - t_S[lower[0]])
        rate = (np.sum(n_censor[:ni]) * rng_pts / span) if span > 0 else 0
        n_censor[ni] = min(round(rate), n_risk[ni])
    else:
        n_censor[ni] = 0

    if n_censor[ni] <= 0:
        cen[lower[ni]:upper[ni]] = 0
        n_censor[ni] = 0
    else:
        counts = _spread_censor(lower[ni], upper[ni], int(n_censor[ni]))
        cen[lower[ni]:upper[ni]] = counts

    n_hat[lower[ni]] = n_risk[ni]
    last = last_i[ni]
    for k in range(lower[ni], upper[ni] + 1):
        if n_int == 1 and k == lower[ni]:
            d[k] = 0
            KM_hat[k] = 1.0
        else:
            d[k] = round(n_hat[k] * (1 - (S[k] / KM_hat[last])))
        KM_hat[k] = KM_hat[last] * (1 - (d[k] / n_hat[k])) if n_hat[k] > 0 else KM_hat[last]
        n_hat[k + 1] = n_hat[k] - d[k] - cen[k]
        if n_hat[k + 1] < 0:
            n_hat[k + 1] = 0
            cen[k] = n_hat[k] - d[k]
        if d[k] != 0:
            last = k

    # ---------- adjust to reported total events ----------
    if tot_events is not None:
        if n_int > 1:
            sumdL = np.sum(d[:upper[ni - 1] + 1])
            if sumdL >= tot_events:
                d[lower[ni]:upper[ni] + 1] = 0
                cen[lower[ni]:upper[ni]] = 0
                n_hat[lower[ni] + 1:upper[ni] + 2] = n_risk[ni]
        else:
            sumdL = 0
        if (sumdL < tot_events) or (n_int == 1):
            sumd = np.sum(d[:upper[ni] + 1])
            guard = 0
            while ((sumd > tot_events) or ((sumd < tot_events) and (n_censor[ni] > 0))):
                guard += 1
                if guard > 10000:
                    break
                n_censor[ni] = n_censor[ni] + (sumd - tot_events)
                if n_censor[ni] <= 0:
                    cen[lower[ni]:upper[ni]] = 0
                    n_censor[ni] = 0
                else:
                    counts = _spread_censor(lower[ni], upper[ni], int(n_censor[ni]))
                    cen[lower[ni]:upper[ni]] = counts
                n_hat[lower[ni]] = n_risk[ni]
                last = last_i[ni]
                for k in range(lower[ni], upper[ni] + 1):
                    if n_int == 1 and k == lower[ni]:
                        d[k] = 0
                        KM_hat[k] = 1.0
                    else:
                        d[k] = round(n_hat[k] * (1 - (S[k] / KM_hat[last])))
                    KM_hat[k] = KM_hat[last] * (1 - (d[k] / n_hat[k])) if n_hat[k] > 0 else KM_hat[last]
                    n_hat[k + 1] = n_hat[k] - d[k] - cen[k]
                    if n_hat[k + 1] < 0:
                        n_hat[k + 1] = 0
                        cen[k] = n_hat[k] - d[k]
                    if d[k] != 0:
                        last = k
                sumd = np.sum(d[:upper[ni] + 1])

    rows = []
    for k in range(n):
        rows += [(t_S[k], 1)] * int(d[k])
        rows += [(t_S[k], 0)] * int(cen[k])
    # patients still at risk after the last clicked point -> censored at last time
    remaining = int(round(n_hat[upper[n_int - 1] + 1]))
    if remaining > 0:
        rows += [(t_S[upper[n_int - 1]], 0)] * remaining
    return np.array(rows, dtype=float) if rows else np.empty((0, 2))
