import pandas as pd
from screen import config

def label_compounds(df, active=config.ACTIVE_MIN, inactive=config.INACTIVE_MAX):
    n_start = len(df)

    # 1. keep exact measurements only
    df = df[df["activity_type"] == "exact"]

    # 2. drop high-variance compounds
    df = df[~df["high_variance"]]

    # 3. label: 1 if pIC50 >= active, 0 if pIC50 <= inactive, else drop
    #    (hint: build the label with a boolean mask for each, then
    #     keep only rows where one of the two is True)
    is_active = df["pIC50"] >= active
    is_inactive = df["pIC50"] <= inactive
    df = df[is_active | is_inactive].copy()

    # 4. label: 1 for active, 0 for inactive
    df["label"] = (df["pIC50"] >= active).astype(int)

    return df  # with a new "label" column

if __name__ == "__main__":
    raw = pd.read_csv("data/stage4_annotated.csv")
    out = label_compounds(raw)
    print("start:", len(raw))
    print("after label:", len(out))
    print("actives:", (out.label == 1).sum())
    print("inactives:", (out.label == 0).sum())
    print("active fraction:", out.label.mean())