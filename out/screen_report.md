# Virtual screening case study: CDK4/cyclin D1

## Setup
- Labels: active pIC50 >= 7.0, inactive pIC50 <= 5.5, gray zone and censored data dropped
- Split: scaffold split, 40% of compounds held out as library source
- Library: all held-out inactives + sampled actives at about 10% active (mean size 179)
- Method: max Tanimoto (Morgan r2, 2048 bits) to known train actives
- Runs: 20 seeds, mean ± std shown

## Results
| Metric | Standard | Strict (sim <= 0.8) |
|---|---|---|
| ROC-AUC | 0.933 ± 0.038 | 0.921 ± 0.044 |
| Library size | 179 ± 19 | 175 ± 18 |
| Actives in library | 18.0 ± 1.9 | 14.0 ± 2.4 |

Gain over best property baseline: +0.18 AUC
| EF5% | 8.313 ± 1.041 | 8.184 ± 2.017 |
| Library size | 179 ± 19 | 175 ± 18 |
| Actives in library | 18.0 ± 1.9 | 14.0 ± 2.4 |

Gain over best property baseline: +0.18 AUC
| EF10% | 6.582 ± 0.917 | 6.649 ± 1.443 |
| Library size | 179 ± 19 | 175 ± 18 |
| Actives in library | 18.0 ± 1.9 | 14.0 ± 2.4 |

Gain over best property baseline: +0.18 AUC
| Actives in top 10 | 8.050 ± 1.276 | 6.450 ± 1.701 |
| Library size | 179 ± 19 | 175 ± 18 |
| Actives in library | 18.0 ± 1.9 | 14.0 ± 2.4 |

Gain over best property baseline: +0.18 AUC
| EF1% (noisy) | 8.247 ± 3.365 | 12.263 ± 0.970 |
| Library size | 179 ± 19 | 175 ± 18 |
| Actives in library | 18.0 ± 1.9 | 14.0 ± 2.4 |

Gain over best property baseline: +0.18 AUC

## Baselines (property-only, best direction, standard mode)
| Property | AUC |
|---|---|
| MW | 0.758 ± 0.070 |
| cLogP | 0.561 ± 0.043 |
| TPSA | 0.672 ± 0.073 |

## Limitations
- 22% of library actives have a train analog above Tanimoto 0.8; the strict column removes them.
- Library is small (about 179 compounds), so EF1% moves a lot between seeds.
- One target, one data source: results do not transfer automatically to other targets.
- Molecular weight alone separates actives from inactives (see baselines), so part of the signal is series-level, not purely activity.
- EF1% is not comparable between columns: strict mode has a lower active fraction, which raises the maximum possible EF1%.
