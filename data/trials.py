"""Trial-level data used in the synthesis.

Hazard ratios for bladder recurrence (instillation versus no instillation; HR < 1 favours
instillation) and the baseline characteristics used to assess comparability between trials.
None means not reported.
"""

TRIALS = [
    {
        "id": "O'Brien 2011",
        "label": "ODMIT-C",
        "reference": "Eur Urol 2011; doi:10.1016/j.eururo.2011.05.064",
        "agent": "Mitomycin C",
        "n_instillation": 120,
        "n_control": 119,
        # The trial reports event counts but no hazard ratio; the estimate derived from those
        # counts in the previous systematic synthesis is used.
        "hr": (0.58, 0.34, 1.00),
    },
    {
        "id": "Ito 2013",
        "label": "Ito 2013",
        "reference": "J Clin Oncol 2013; doi:10.1200/JCO.2012.45.2128",
        "agent": "Pirarubicin",
        "n_instillation": 36,
        "n_control": 36,
        "hr": (0.35, 0.14, 0.91),
    },
    {
        "id": "Suzuki 2025",
        "label": "Suzuki 2025",
        "reference": "World J Urol 2025; doi:10.1007/s00345-025-05557-w",
        "agent": "Pirarubicin",
        "n_instillation": 42,
        "n_control": 38,
        "hr": (0.50, 0.25, 0.99),
    },
    {
        "id": "Ito 2026",
        "label": "JCOG1403",
        "reference": "Lancet Oncol 2026; doi:10.1016/S1470-2045(26)00130-0",
        "agent": "Pirarubicin",
        "n_instillation": 153,
        "n_control": 151,
        # Fine-Gray subdistribution hazard ratio, the only estimate published for this outcome.
        "hr": (0.67, 0.44, 1.00),
    },
]

# Baseline characteristics, one value per trial in the order of TRIALS.
# Ito 2013 reports no median age; the value is the cut-point of its age dichotomy.
CHARACTERISTICS = {
    "age_median":            [70.5, 69.0, 77.0, 70.0],
    "pct_male":              [None, 59.7, None, 74.3],
    "pct_muscle_invasive":   [40.1, 45.8, 42.5, 53.0],
    "pct_high_grade":        [39.7, 45.8, 78.4, 79.4],
    "pct_ureteral":          [None, 40.3, 38.8, 51.3],
    "pct_cis":               [None, 5.6, 10.0, 22.6],
    "pct_positive_cytology": [None, 63.9, None, None],
    "pct_urs_biopsy":        [None, None, 52.5, 37.2],
    "pct_open_surgery":      [84.48, 54.2, 0.0, 8.6],
    "pct_adjuvant_chemo":    [0.0, 19.4, 0.0, 29.3],
    "timing_h":              [168, 48, 0.0, 24],
    "retention_min":         [60, 30, 30, 30],
    "accrual_mid_year":      [2003.0, 2006.5, 2015.5, 2018.0],
    "n_analysed":            [239, 72, 80, 304],
    "fu_median_mo":          [12.0, 19.3, 60.3, 51.6],
    "ctrl_recurrence_1y":    [26.9, 31.8, None, None],
}
