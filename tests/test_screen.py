import numpy as np
import pandas as pd
from screen.labels import label_compounds
from screen.split import scaffold_split, make_library
from screen.metrics import auc, enrichment_factor, hits_in_top


def make_df():
    # 40 rows: 10 scaffolds x 4 compounds, mixed potencies
    rng = np.random.default_rng(0)
    return pd.DataFrame({
        "activity_type": ["exact"] * 40,
        "high_variance": [False] * 40,
        "pIC50": rng.choice([4.0, 5.0, 6.2, 7.5, 8.5], size=40),
        "scaffold": [f"S{i // 4}" for i in range(40)],
    })


def test_labels_thresholds_and_gray_zone():
    out = label_compounds(make_df(), active=7.0, inactive=5.5)
    assert set(out["label"]) <= {0, 1}
    assert not out["pIC50"].between(5.5, 7.0, inclusive="neither").any()
    assert (out.loc[out.label == 1, "pIC50"] >= 7.0).all()


def test_labels_drop_censored_and_high_variance():
    df = make_df()
    df.loc[0, "activity_type"] = "censored_only"
    df.loc[1, "high_variance"] = True
    out = label_compounds(df)
    assert 0 not in out.index and 1 not in out.index


def test_scaffold_split_has_no_overlap():
    out = label_compounds(make_df())
    train, test = scaffold_split(out, test_frac=0.4, seed=1)
    assert len(set(train.scaffold) & set(test.scaffold)) == 0
    assert len(train) + len(test) == len(out)


def test_make_library_active_fraction():
    df = pd.DataFrame({"label": [0] * 90 + [1] * 50})
    lib = make_library(df, active_frac=0.1, seed=0)
    assert lib["label"].sum() == 10
    assert len(lib) == 100


def test_auc_perfect_and_reversed():
    perfect = pd.DataFrame({"label": [1, 1, 0, 0], "score": [0.9, 0.8, 0.2, 0.1]})
    reversed_ = pd.DataFrame({"label": [0, 0, 1, 1], "score": [0.9, 0.8, 0.2, 0.1]})
    assert auc(perfect) == 1.0
    assert auc(reversed_) == 0.0


def test_enrichment_factor_hand_built():
    # 10 compounds, 2 actives, both in the top 2 -> EF20% = (2/2) / (2/10) = 5
    ranked = pd.DataFrame({"label": [1, 1, 0, 0, 0, 0, 0, 0, 0, 0]})
    assert enrichment_factor(ranked, 0.2) == 5.0
    assert hits_in_top(ranked, 2) == 2