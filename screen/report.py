import pandas as pd
from screen import config


def _row(df, col, digits=3):
    return f"{df[col].mean():.{digits}f} ± {df[col].std():.{digits}f}"


def render_report(std, strict):
    lines = [
        "# Virtual screening case study: CDK4/cyclin D1",
        "",
        "## Setup",
        f"- Labels: active pIC50 >= {config.ACTIVE_MIN}, inactive pIC50 <= {config.INACTIVE_MAX}, gray zone and censored data dropped",
        f"- Split: scaffold split, {int(config.TEST_FRAC * 100)}% of compounds held out as library source",
        f"- Library: all held-out inactives + sampled actives at about {int(config.ACTIVE_FRAC * 100)}% active (mean size {std['n_lib'].mean():.0f})",
        "- Method: max Tanimoto (Morgan r2, 2048 bits) to known train actives",
        f"- Runs: {len(std)} seeds, mean ± std shown",
        "",
        "## Results",
        "| Metric | Standard | Strict (sim <= %.1f) |" % config.STRICT_CUT,
        "|---|---|---|",
    ]
    for col, label in [("auc", "ROC-AUC"), ("ef5", "EF5%"), ("ef10", "EF10%"),
                       ("hits_top10", "Actives in top 10"), ("ef1", "EF1% (noisy)")]:
        lines.append(f"| {label} | {_row(std, col)} | {_row(strict, col)} |")
        lines.append(f"| Library size | {_row(std, 'n_lib', 0)} | {_row(strict, 'n_lib', 0)} |")
        lines.append(f"| Actives in library | {_row(std, 'n_act', 1)} | {_row(strict, 'n_act', 1)} |")
        gap = std["auc"].mean() - max(std["base_MW"].mean(), std["base_cLogP"].mean(), std["base_TPSA"].mean())
        lines.append(f"\nGain over best property baseline: +{gap:.2f} AUC")
        
    lines += [
        "",
        "## Baselines (property-only, best direction, standard mode)",
        "| Property | AUC |",
        "|---|---|",
    ]
    for col in ["MW", "cLogP", "TPSA"]:
        lines.append(f"| {col} | {_row(std, 'base_' + col)} |")

        

    lines += [
        "",
        "## Limitations",
        f"- {std['leak_frac'].mean() * 100:.0f}% of library actives have a train analog above Tanimoto {config.STRICT_CUT}; the strict column removes them.",
        "- Library is small (about %d compounds), so EF1%% moves a lot between seeds." % std["n_lib"].mean(),
        "- One target, one data source: results do not transfer automatically to other targets.",
        "- Molecular weight alone separates actives from inactives (see baselines), so part of the signal is series-level, not purely activity.",
        "- EF1% is not comparable between columns: strict mode has a lower active fraction, which raises the maximum possible EF1%.",
        "",
    ]
    return "\n".join(lines)


def write_report(path="out/screen_report.md"):
    std = pd.read_csv("out/metrics_standard.csv")
    strict = pd.read_csv("out/metrics_strict.csv")
    with open(path, "w") as f:
        f.write(render_report(std, strict))
    print("wrote", path)


if __name__ == "__main__":
    write_report()