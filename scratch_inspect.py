import pandas as pd

df = pd.read_csv("data/stage4_annotated.csv")
print("Shape:", df.shape)
print("Columns:", list(df.columns))

for col in df.columns:
    low = col.lower()
    if any(k in low for k in ("pic50", "scaffold", "censor", "relation", "activity_type")):
        print(f"\n--- {col} (dtype={df[col].dtype}, nulls={df[col].isna().sum()}) ---")
        print(df[col].value_counts(dropna=False).head(10))