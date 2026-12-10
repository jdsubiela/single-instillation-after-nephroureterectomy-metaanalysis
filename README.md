# Single intravesical chemotherapy instillation after nephroureterectomy: a meta-analysis of randomised trials

EAU Young Academic Urologists (YAU) Urothelial group.

This repository reproduces the numerical results of the meta-analysis from the data extracted from the four randomised trials (ODMIT-C, Ito 2013, Suzuki 2025, JCOG1403) and from the digitized Kaplan-Meier curves. It covers three analyses:

- **Aggregate-data meta-analysis.** Log hazard ratios for bladder recurrence pooled with a DerSimonian-Laird random-effects model and a modified Hartung-Knapp confidence interval, with I², τ², Cochran Q and a 95% prediction interval; a conventional Wald interval is given for comparison.
- **Comparability of trials.** Baseline characteristics rescaled across trials and summarised, for each trial, as the mean absolute deviation from the cross-trial median.
- **Reconstructed individual patient data.** Data reconstructed from the published curves and numbers at risk with the Guyot (2012) algorithm, checked against the digitized points and the published hazard ratios, and pooled for the three trials that publish a Kaplan-Meier curve. Kaplan-Meier estimates and the restricted mean time free of bladder recurrence are given at 12 months, where follow-up in ODMIT-C ends.

The analysis is deterministic.

## How to run

```
pip install -r requirements.txt
python run_all.py
```

Results are written to `results/`:

- `synthesis.json`: aggregate-data meta-analysis
- `comparability.json`: atypicality of each trial and range of each characteristic
- `reconstruction_qa.json`: validation of each reconstructed arm and trial
- `reconstructed_km.json`: Kaplan-Meier estimates, numbers at risk and restricted mean survival time on the pooled reconstructed data
- `reconstructed_ipd/`: reconstructed individual patient data, regenerated on every run (not tracked)

## Layout

```
run_all.py                  single entry point
data/trials.py              hazard ratios and baseline characteristics of each trial
data/km_curves.py           numbers at risk and event totals for each reconstructed arm
data/digitized/             digitized Kaplan-Meier coordinates (time in months, survival 0-1)
instillma/pooling.py        DerSimonian-Laird and modified Hartung-Knapp pooling
instillma/comparability.py  atypicality of each trial
instillma/guyot.py          Guyot algorithm for IPD reconstruction
instillma/reconstruction.py reconstruction of every arm and validation checks
instillma/ipd_analysis.py   Kaplan-Meier and restricted mean survival time analyses
```

## Software

Python 3.14.6, numpy 2.4.2, scipy 1.17.1, pandas 2.3.3, lifelines 0.30.1.
