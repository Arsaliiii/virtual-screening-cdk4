import numpy as np
import pandas as pd
from screen.labels import label_compounds


def make_library(test, active_frac=0.1, seed=0):
    inactives = test[test["label"] == 0]
    actives = test[test["label"] == 1]

    # how many actives give the target fraction?
    n_act = int(round(len(inactives) * active_frac / (1 - active_frac)))
    n_act = min(n_act, len(actives))   # can't take more than exist

    picked = actives.sample(n=n_act, random_state=seed)
    return pd.concat([inactives, picked])


def scaffold_split(df, test_frac=0.3, seed=0):
    rng = np.random.default_rng(seed)

    # shuffle the unique scaffolds
    scaffolds = rng.permutation(df["scaffold"].unique())

    # how many compounds each scaffold has
    sizes = df["scaffold"].value_counts()

    # move whole scaffolds into test until test is ~30% of rows
    target = test_frac * len(df)
    test_scaffolds = []
    n_test = 0
    for s in scaffolds:
        if n_test >= target:
            break
        test_scaffolds.append(s)
        n_test += sizes[s]

    is_test = df["scaffold"].isin(test_scaffolds)
    return df[~is_test], df[is_test]   # train, test


if __name__ == "__main__":
    raw = pd.read_csv("data/stage4_annotated.csv")
    df = label_compounds(raw)

    train, test = scaffold_split(df, seed=0)
    print("train:", len(train), "| test:", len(test))
    print("train actives/inactives:", (train.label == 1).sum(), (train.label == 0).sum())
    print("test actives/inactives:", (test.label == 1).sum(), (test.label == 0).sum())
    print("shared scaffolds (must be 0):", len(set(train.scaffold) & set(test.scaffold)))

    library = make_library(test, seed=0)
    print("library size:", len(library))
    print("library actives:", library.label.sum())
    print("library active fraction:", library.label.mean())