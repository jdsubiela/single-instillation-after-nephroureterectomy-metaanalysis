"""Single entry point: reproduces the numerical results and writes them to results/."""
import json
from pathlib import Path

import pandas as pd

from data.km_curves import KM_CURVES
from data.trials import CHARACTERISTICS, TRIALS
from instillma import comparability, ipd_analysis, pooling, reconstruction

OUT = Path(__file__).resolve().parent / "results"
IPD = OUT / "reconstructed_ipd"
HORIZON = 12  # months: follow-up in ODMIT-C ends at 12 months


def save(name, obj):
    (OUT / name).write_text(json.dumps(obj, indent=2), encoding="utf-8")
    print(f"  results/{name}")


def main():
    IPD.mkdir(parents=True, exist_ok=True)

    # 1. Aggregate-data meta-analysis (forest plot)
    rows = [pooling.log_hr(*t["hr"]) for t in TRIALS]
    y, se = [r[0] for r in rows], [r[1] for r in rows]
    synthesis = {
        "trials": [{"id": t["id"], "label": t["label"], "hr": t["hr"][0],
                    "ci": list(t["hr"][1:])} for t in TRIALS],
        "random_effects_hk": pooling.random_effects(y, se, "HK"),
        "random_effects_wald": pooling.random_effects(y, se, "Wald"),
    }
    for t, w in zip(synthesis["trials"], synthesis["random_effects_hk"]["weights_pct"]):
        t["weight_pct"] = w

    # 2. Comparability of trials
    scores = comparability.atypicality(CHARACTERISTICS, len(TRIALS))
    comp = {"atypicality": {t["id"]: s for t, s in zip(TRIALS, scores)},
            "ranges": comparability.ranges(CHARACTERISTICS)}

    # 3. Reconstructed individual patient data (Kaplan-Meier)
    pooled = {"instillation": [], "control": []}
    qa = {}
    for trial, cfg in KM_CURVES.items():
        arms, arm_qa = reconstruction.reconstruct_trial(cfg)
        hr, ci = reconstruction.cox_hr(arms)
        qa[trial] = {"arms": arm_qa, "hr_reconstructed": hr, "ci_reconstructed": ci,
                     "hr_published": cfg["published_hr"][0],
                     "ci_published": list(cfg["published_hr"][1:])}
        for arm, df in arms.items():
            pooled[arm].append(df.assign(trial=trial))
            name = trial.replace(" ", "_").replace("'", "")
            df.to_csv(IPD / f"{name}_{arm}.csv", index=False)
    inst = pd.concat(pooled["instillation"])
    ctrl = pd.concat(pooled["control"])
    inst, ctrl = inst[inst["time"] > 0], ctrl[ctrl["time"] > 0]
    risk_times = [0, 3, 6, 9, 12]
    km = {
        "trials": list(KM_CURVES),
        "horizon_months": HORIZON,
        "instillation": ipd_analysis.km_summary(inst, HORIZON, risk_times),
        "control": ipd_analysis.km_summary(ctrl, HORIZON, risk_times),
        "risk_times": risk_times,
        "rmst": ipd_analysis.rmst_difference(inst, ctrl, HORIZON),
        "control_share_of_12_month_risk": ipd_analysis.share_of_risk_by(ctrl, HORIZON, [6, 9]),
    }

    print("Writing:")
    save("synthesis.json", synthesis)
    save("comparability.json", comp)
    save("reconstruction_qa.json", qa)
    save("reconstructed_km.json", km)

    p = synthesis["random_effects_hk"]
    print(f"\nPooled HR {p['hr']:.2f} (95% CI {p['ci'][0]:.2f} to {p['ci'][1]:.2f}), "
          f"I2 {p['I2']:.0f}%, prediction interval {p['prediction_interval'][0]:.2f} "
          f"to {p['prediction_interval'][1]:.2f}")
    print("Atypicality: " + ", ".join(f"{k} {v:.2f}" for k, v in comp["atypicality"].items()))
    i, c, r = km["instillation"], km["control"], km["rmst"]
    print(f"Free of bladder recurrence at {HORIZON} months: {i['survival']:.2f} "
          f"({i['ci'][0]:.2f} to {i['ci'][1]:.2f}) vs {c['survival']:.2f} "
          f"({c['ci'][0]:.2f} to {c['ci'][1]:.2f})")
    print(f"RMST difference at {HORIZON} months: {r['difference']:.2f} months "
          f"({r['ci'][0]:.2f} to {r['ci'][1]:.2f})")


if __name__ == "__main__":
    main()
