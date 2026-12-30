"""Benchmark the drug-likeness filters against the approved small molecules in ChEMBL.

Question: do the published rules implemented here separate approved oral drugs from
approved drugs given by injection, which is what the rules are meant to do?

Input:  data/public/chembl_approved.csv, written by validation/fetch_chembl_approved.py
Output: validation/chembl_benchmark_molecules.csv  one row per molecule
        validation/chembl_benchmark_summary.csv    pass rates and tests
        validation/chembl_benchmark.png            pass rates and QED distributions

Oral and parenteral are the route flags recorded in ChEMBL. "Parenteral only" means a
molecule flagged parenteral and not oral; molecules flagged both, or neither, are left
out of the comparison but are kept in the overall pass rates.
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem, RDLogger

from drugability_toolkit import DrugLikenessFilter, MolecularDescriptorCalculator

RDLogger.DisableLog("rdApp.*")

DATA = ROOT / "data" / "public" / "chembl_approved.csv"
HERE = Path(__file__).resolve().parent
RULES = ["Lipinski", "Veber", "Ghose", "Egan", "Lead_like"]
APPLICABLE = (100, 1000)  # Da; the rules were derived for molecules in this range


def profile(frame: pd.DataFrame) -> pd.DataFrame:
    """Apply every rule to every molecule and return one row per molecule."""
    rules, calculator, rows = DrugLikenessFilter(), MolecularDescriptorCalculator(), []
    for record in frame.itertuples():
        if Chem.MolFromSmiles(record.smiles) is None:
            continue
        try:
            descriptors = calculator.calculate_all_descriptors(record.smiles)
            row = {"chembl_id": record.chembl_id, "name": record.name,
                   "oral": record.oral is True, "parenteral": record.parenteral is True,
                   "MW": descriptors["MW"], "LogP": descriptors["LogP"],
                   "TPSA": descriptors["TPSA"], "QED": descriptors["QED"],
                   "Lipinski": rules.lipinski_rule_of_five(record.smiles)[0],
                   "Veber": rules.veber_rules(record.smiles)[0],
                   "Ghose": rules.ghose_filter(record.smiles)[0],
                   "Egan": rules.egan_rules(record.smiles)[0],
                   "Lead_like": rules.lead_likeness(record.smiles)[0]}
        except (ValueError, KeyError, TypeError):
            continue
        rows.append(row)
    return pd.DataFrame(rows)


def compare(oral: pd.DataFrame, parenteral: pd.DataFrame) -> pd.DataFrame:
    """Pass rate per rule in each group, with an odds ratio and a Fisher exact test."""
    from scipy.stats import fisher_exact

    rows = []
    for rule in RULES:
        table = [[int(oral[rule].sum()), int((~oral[rule]).sum())],
                 [int(parenteral[rule].sum()), int((~parenteral[rule]).sum())]]
        odds_ratio, p_value = fisher_exact(table)
        rows.append({"rule": rule,
                     "oral_pass_%": round(100 * oral[rule].mean(), 1),
                     "parenteral_only_pass_%": round(100 * parenteral[rule].mean(), 1),
                     "odds_ratio": round(odds_ratio, 2),
                     "fisher_p": f"{p_value:.2e}"})
    return pd.DataFrame(rows)


def figure(results: pd.DataFrame, oral: pd.DataFrame, parenteral: pd.DataFrame, path: Path):
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.2))

    positions = range(len(RULES))
    width = 0.38
    left.bar([p - width / 2 for p in positions], [100 * oral[r].mean() for r in RULES],
             width, label=f"oral (n = {len(oral)})", color="#3B6EA5", edgecolor="black", linewidth=0.6)
    left.bar([p + width / 2 for p in positions], [100 * parenteral[r].mean() for r in RULES],
             width, label=f"parenteral only (n = {len(parenteral)})", color="#C4703A",
             edgecolor="black", linewidth=0.6)
    left.set_xticks(list(positions))
    left.set_xticklabels([r.replace("_", "-") for r in RULES])
    left.set_ylabel("Molecules passing (%)")
    left.set_ylim(0, 100)
    left.set_title("a", loc="left", fontweight="bold")
    left.legend(frameon=False)
    left.spines[["top", "right"]].set_visible(False)

    bins = [i / 20 for i in range(21)]
    right.hist(oral["QED"], bins=bins, density=True, histtype="step", linewidth=1.8,
               color="#3B6EA5", label="oral")
    right.hist(parenteral["QED"], bins=bins, density=True, histtype="step", linewidth=1.8,
               color="#C4703A", label="parenteral only")
    right.set_xlabel("QED")
    right.set_ylabel("Density")
    right.set_title("b", loc="left", fontweight="bold")
    right.legend(frameon=False)
    right.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    if not DATA.exists():
        print("Run 'python validation/fetch_chembl_approved.py' first.")
        return 1
    try:
        import scipy  # noqa: F401
    except ImportError:
        print('This benchmark needs scipy. Install it with: pip install ".[validation]"')
        return 1

    frame = pd.read_csv(DATA)
    results = profile(frame)
    results.to_csv(HERE / "chembl_benchmark_molecules.csv", index=False)
    print(f"Profiled {len(results)} of {len(frame)} approved small molecules from ChEMBL.")

    outside = ((results["MW"] < APPLICABLE[0]) | (results["MW"] > APPLICABLE[1])).sum()
    print(f"{outside} fall outside {APPLICABLE[0]}-{APPLICABLE[1]} Da, where these rules "
          f"do not apply; they are kept in the totals below and are worth excluding for "
          f"any conclusion about the rules themselves.")

    print("\nPass rate over all approved small molecules:")
    overall = (100 * results[RULES].mean()).round(1)
    print(overall.to_string())

    oral = results[results["oral"]]
    parenteral = results[results["parenteral"] & ~results["oral"]]
    table = compare(oral, parenteral)
    print(f"\nOral (n = {len(oral)}) against parenteral only (n = {len(parenteral)}):")
    print(table.to_string(index=False))

    from scipy.stats import mannwhitneyu
    statistic, p_value = mannwhitneyu(oral["QED"], parenteral["QED"])
    print(f"\nQED median {oral['QED'].median():.3f} oral against "
          f"{parenteral['QED'].median():.3f} parenteral only, Mann-Whitney p = {p_value:.2e}")

    summary = pd.concat([
        table,
        pd.DataFrame([{"rule": "QED (median)", "oral_pass_%": round(oral["QED"].median(), 3),
                       "parenteral_only_pass_%": round(parenteral["QED"].median(), 3),
                       "odds_ratio": "", "fisher_p": f"{p_value:.2e}"}])])
    summary.to_csv(HERE / "chembl_benchmark_summary.csv", index=False)

    figure(results, oral, parenteral, HERE / "chembl_benchmark.png")
    print("\nWritten: validation/chembl_benchmark_molecules.csv, "
          "validation/chembl_benchmark_summary.csv, validation/chembl_benchmark.png")
    return 0


if __name__ == "__main__":
    sys.exit(main())
