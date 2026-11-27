import os
import pandas as pd

from screen import config
from screen.labels import label_compounds
from screen.split import scaffold_split, make_library
from screen.rank import rank_library
from screen.metrics import all_metrics
from screen.metrics import all_metrics, baseline_aucs
from screen.report import write_report

def run(df, strict_cut=None):
    rows = []
    for seed in range(config.N_SEEDS):
        train, test = scaffold_split(df, test_frac=config.TEST_FRAC, seed=seed)
        library = make_library(test, active_frac=config.ACTIVE_FRAC, seed=seed)
        ranked = rank_library(train, library)

        # leak diagnostic, measured before any pruning
        act = ranked[ranked["label"] == 1]
        leak = (act["score"] > config.STRICT_CUT).mean()

        if strict_cut is not None:
            ranked = ranked[ranked["score"] <= strict_cut]
        if ranked["label"].nunique() < 2:   # can't compute AUC with one class
            continue

        m = all_metrics(ranked)
        m.update(baseline_aucs(ranked))
        m["n_lib"] = len(ranked)
        m["n_act"] = int(ranked["label"].sum())
        m["leak_frac"] = leak
        rows.append(m)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    raw = pd.read_csv("data/stage4_annotated.csv")
    df = label_compounds(raw)

    os.makedirs("out", exist_ok=True)
    for name, cut in [("standard", None), ("strict", config.STRICT_CUT)]:
        res = run(df, strict_cut=cut)
        res.to_csv(f"out/metrics_{name}.csv", index=False)
        print(f"\n=== {name} ({len(res)} seeds) ===")
        print(res.agg(["mean", "std"]).round(3).T)

    write_report()    # <- new, same indent as the "for"? No: one level in, outside the loop