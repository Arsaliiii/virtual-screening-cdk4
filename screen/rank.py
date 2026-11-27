import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from screen import config
from screen.labels import label_compounds
from screen.split import scaffold_split, make_library

_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def fingerprints(smiles_list):
    fps = []
    for s in smiles_list:
        mol = Chem.MolFromSmiles(s) if isinstance(s, str) else None
        fps.append(_gen.GetFingerprint(mol) if mol is not None else None)
    return fps


def rank_library(train, library):
    queries = train[train["label"] == 1]
    q_fps = [fp for fp in fingerprints(queries["parent_smiles"]) if fp is not None]
    lib_fps = fingerprints(library["parent_smiles"])

    scores = []
    for fp in lib_fps:
        if fp is None or len(q_fps) == 0:
            scores.append(0.0)
        else:
            scores.append(float(max(DataStructs.BulkTanimotoSimilarity(fp, q_fps))))

    out = library.copy()
    out["score"] = scores
    return out.sort_values("score", ascending=False)


if __name__ == "__main__":
    raw = pd.read_csv("data/stage4_annotated.csv")
    df = label_compounds(raw)

    train, test = scaffold_split(df, test_frac=config.TEST_FRAC, seed=0)
    library = make_library(test, active_frac=config.ACTIVE_FRAC, seed=0)
    ranked = rank_library(train, library)

    print("library:", len(library), "| actives:", library.label.sum())
    print("\nTop 10:")
    print(ranked.head(10)[["chembl_id", "label", "score"]])
    print("\nMean score by label:")
    print(ranked.groupby("label")["score"].mean())