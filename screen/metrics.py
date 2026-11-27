import numpy as np
from sklearn.metrics import roc_auc_score

def auc(ranked):
    return roc_auc_score(ranked["label"], ranked["score"])

def enrichment_factor(ranked, frac):
    # ranked must already be sorted by score, descending
    n_top = max(1, int(round(len(ranked) * frac)))
    top = ranked.head(n_top)
    hit_rate_top = top["label"].mean()
    hit_rate_all = ranked["label"].mean()
    return hit_rate_top / hit_rate_all

def hits_in_top(ranked, n):
    return int(ranked.head(n)["label"].sum())

def all_metrics(ranked):
    return {
        "auc": auc(ranked),
        "ef1": enrichment_factor(ranked, 0.01),
        "ef5": enrichment_factor(ranked, 0.05),
        "ef10": enrichment_factor(ranked, 0.10),
        "hits_top10": hits_in_top(ranked, 10),
    }

def baseline_aucs(library):
    out = {}
    for col in ["MW", "cLogP", "TPSA"]:
        a = roc_auc_score(library["label"], library[col])
        out[f"base_{col}"] = max(a, 1 - a)   # direction doesn't matter for this check
    return out

if __name__ == "__main__":
    import pandas as pd
    from screen import config
    from screen.labels import label_compounds
    from screen.split import scaffold_split, make_library
    from screen.rank import rank_library

    raw = pd.read_csv("data/stage4_annotated.csv")
    df = label_compounds(raw)

    train, test = scaffold_split(df, test_frac=config.TEST_FRAC, seed=0)
    library = make_library(test, active_frac=config.ACTIVE_FRAC, seed=0)
    ranked = rank_library(train, library)

    print("library:", len(library), "| actives:", library.label.sum())
    print("\nReal metrics (seed 0):")
    for k, v in all_metrics(ranked).items():
        print(f"  {k}: {v:.3f}")

    # sanity check: shuffle labels, AUC should land near 0.5
    shuffled = ranked.copy()
    shuffled["label"] = shuffled["label"].sample(frac=1, random_state=0).values
    print("\nShuffled-label AUC (should be ~0.5):", round(auc(shuffled), 3))