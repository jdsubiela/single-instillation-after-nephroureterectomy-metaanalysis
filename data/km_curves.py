"""Inputs for reconstructing individual patient data from the published Kaplan-Meier curves.

For each trial and arm: the digitized curve (data/digitized/, time in months, survival 0-1,
resampled on a 0.25-month grid), the numbers-at-risk table as printed, and the total number
of events when reported. The three trials that publish a Kaplan-Meier curve for bladder
recurrence are included.
"""

KM_CURVES = {
    "O'Brien 2011": {
        "published_hr": (0.58, 0.34, 1.00),
        # No numbers-at-risk table is published: the reconstruction uses a single interval
        # anchored to the arm size and the reported number of events at 12 months.
        "arms": {
            "instillation": {"file": "obrien2011_instillation.csv",
                             "risk_t": [0], "risk_n": [120], "events": 21},
            "control": {"file": "obrien2011_control.csv",
                        "risk_t": [0], "risk_n": [119], "events": 32},
        },
    },
    "Ito 2013": {
        "published_hr": (0.35, 0.14, 0.91),
        "arms": {
            "instillation": {"file": "ito2013_instillation.csv",
                             "risk_t": [0, 6, 12, 18, 24, 30],
                             "risk_n": [36, 31, 30, 27, 25, 6], "events": None},
            "control": {"file": "ito2013_control.csv",
                        "risk_t": [0, 6, 12, 18, 24, 30],
                        "risk_n": [36, 28, 23, 18, 16, 5], "events": None},
        },
    },
    "Suzuki 2025": {
        "published_hr": (0.50, 0.25, 0.99),
        "arms": {
            "instillation": {"file": "suzuki2025_instillation.csv",
                             "risk_t": [0, 12, 24, 36, 48, 60, 72, 84, 96, 108, 120, 132],
                             "risk_n": [42, 30, 26, 22, 18, 13, 9, 7, 5, 5, 3, 1],
                             "events": None},
            "control": {"file": "suzuki2025_control.csv",
                        "risk_t": [0, 12, 24, 36, 48, 60, 72, 84, 96, 108, 120, 132],
                        "risk_n": [38, 24, 18, 16, 13, 10, 3, 2, 1, 0, 0, 0],
                        "events": None},
        },
    },
}
