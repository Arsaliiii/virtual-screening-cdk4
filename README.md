# Ligand-Based Virtual Screening Case Study: CDK4/cyclin D1

A reproducible pipeline that ranks a compound library by similarity to known actives, and measures how well that ranking recovers real actives on held-out chemistry. Built as a case study of the prioritization step in an early-stage drug discovery workflow.

## Result

On 20 scaffold-split runs (library of about 175 to 180 compounds, about 10% active):

| Metric | Standard | Strict (near-copies removed) |
|---|---|---|
| ROC-AUC | 0.933 ± 0.038 | 0.921 ± 0.044 |
| Actives in the top 10 | 8.1 ± 1.3 | 6.5 ± 1.7 |

- A client testing the 10 top-ranked compounds should expect about 6 to 7 real actives under the conservative setting.
- Molecular weight alone reaches AUC 0.76 on this dataset, so the gain from fingerprint similarity is about +0.17 AUC.
- Full tables, baselines and limitations: `out/screen_report.md`

## Method

1. **Labels:** active if pIC50 >= 7.0, inactive if pIC50 <= 5.5. Gray-zone compounds, censored measurements (`<`, `>`) and high-variance compounds are dropped. This leaves 1073 compounds (681 active, 392 inactive).
2. **Scaffold split:** whole Murcko scaffolds go to either the query pool or the held-out set, never both, to limit analog leakage.
3. **Realistic library:** the raw data is 63% active, which makes enrichment metrics meaningless. The test library keeps all held-out inactives plus a random sample of held-out actives, giving about 10% actives.
4. **Ranking:** each library compound is scored by its highest Tanimoto similarity (Morgan radius 2, 2048 bits) to any known active in the query pool.
5. **Evaluation:** ROC-AUC, enrichment factors, and actives in the top 10, averaged over 20 seeds. Each seed changes both the split and the active sample.
6. **Strict mode:** removes library compounds with similarity above 0.8 to any query active, which removes near-copies.
7. **Baselines:** AUC of molecular weight, cLogP and TPSA alone, as a check that the screen is doing more than separating compound series by size.

## Data

- Source: ChEMBL IC50 export for CDK4/cyclin D1 (CHEMBL1907601).
- Raw export: 2204 rows, curated to 1909 unique parent structures by the [compound curation pipeline](https://github.com/Arsaliiii/compound-curation-pipeline)
- Input to this project: `data/stage4_annotated.csv` (output of that pipeline)

## Run it

```bash
conda install -c conda-forge rdkit pandas numpy scikit-learn pytest

# place data/stage4_annotated.csv in data/
python run_screen.py     # runs both modes over 20 seeds, writes out/
pytest -q                # 6 tests
```

## Run with Docker

```bash
docker build -t virtual-screening-cdk4 .
docker run --rm virtual-screening-cdk4          # runs the tests, needs no data

docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD/data:/app/data" -v "$PWD/out:/app/out" \
  virtual-screening-cdk4 python run_screen.py   # full run, writes out/
```

Outputs: `out/metrics_standard.csv`, `out/metrics_strict.csv`, `out/screen_report.md`.

Thresholds, library composition, seed count and the strict cutoff are set in `screen/config.py`.

## Structure

```
screen/
  config.py    thresholds and run settings
  labels.py    active/inactive labeling and filtering
  split.py     scaffold split and library construction
  rank.py      fingerprints and similarity ranking
  metrics.py   AUC, enrichment factor, baselines
  report.py    markdown report generator
run_screen.py  full multi-seed run
tests/         pytest suite
```

## Limitations

- **Small library.** About 175 compounds means EF1% rests on one or two compounds and varies a lot between seeds. AUC and the top-10 hit count are the more reliable numbers.
- **Analog leakage.** About 22% of library actives have a query active above Tanimoto 0.8, even after the scaffold split. The strict column removes them.
- **Series effects.** Molecular weight alone separates the labels (AUC 0.76), so part of the signal reflects chemical series, not pure activity.
- **One target.** Results do not transfer automatically to other targets or to prospective screening.
- **Ligand-based only.** Docking and ADMET filtering are not part of this version.

## License

Code: MIT.
