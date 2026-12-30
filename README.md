# Drugability Toolkit

**Interpretable, rule-based developability profiles for small molecules, built on RDKit.**

[![tests](https://github.com/Oluwaseun-O-Ajayi/drugability-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/Oluwaseun-O-Ajayi/drugability-toolkit/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21652623.svg)](https://doi.org/10.5281/zenodo.21652623)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Drugability Toolkit turns a SMILES string into a single, readable profile: physicochemical descriptors, the published drug-likeness rules (Lipinski, Veber, Ghose, Egan, lead-likeness), the quantitative estimate of drug-likeness (QED), the Ertl and Schuffenhauer synthetic accessibility score, PAINS and Brenk structural alerts, qualitative ADMET flags and plain-language suggestions for which properties to adjust. Every number is traceable to an RDKit function or a stated threshold.

## Scope and limitations

- Intended for teaching, for a first look at a compound set, and for transparent triage. It does not replace experimental ADMET or pharmacokinetic studies.
- **Descriptors, rule filters, QED, the SA score and structural alerts** use RDKit implementations of published methods.
- **ADMET flags** are qualitative heuristics with thresholds chosen by the author from common medicinal-chemistry rules of thumb. They have not been validated against experimental ADMET data and are labelled as heuristics in every output. Mutagenicity is not assessed.
- Rules derived from oral small-molecule drugs do not transfer to peptides, macrocycles, natural products or other beyond-rule-of-five chemistry.

## Installation

Requires Python 3.9 or later. RDKit is installed from PyPI as a dependency.

```bash
git clone https://github.com/Oluwaseun-O-Ajayi/drugability-toolkit.git
cd drugability-toolkit
pip install .            # or: pip install ".[test]" to include the test dependencies
```

## Quick start

```python
from drugability_toolkit import (ADMETFlags, DrugLikenessFilter, LeadOptimizer,
                                 MolecularDescriptorCalculator, SyntheticAccessibilityScorer)

smiles = "CC(=O)Oc1ccccc1C(=O)O"  # aspirin

descriptors = MolecularDescriptorCalculator().calculate_all_descriptors(smiles)
print(f"MW {descriptors['MW']:.1f}, logP {descriptors['LogP']:.2f}, QED {descriptors['QED']:.2f}")

passes, details = DrugLikenessFilter().lipinski_rule_of_five(smiles)
print("Lipinski:", "pass" if passes else "fail", f"({details['violations']} violations)")

sa = SyntheticAccessibilityScorer().calculate_sa_score(smiles)
print(f"SA score {sa['SA_score']:.2f}: {sa['interpretation']}")

flags = ADMETFlags().predict_all(smiles)
print("BBB flag:", flags["Distribution"]["BBB_penetration"],
      "| Brenk alerts:", flags["Toxicity"]["Brenk_alerts"] or "none")

LeadOptimizer().print_report(smiles, "Aspirin")
```

More complete scripts are in `examples/` (single molecules, batch screening of a small library, ADMET flags and lead assessment). Five reproducible case studies, each with a question, bundled input data and saved results, are described in [`examples/CASE_STUDIES.md`](examples/CASE_STUDIES.md).

## Validation

The rule implementations are benchmarked against the 3,311 approved small molecules in ChEMBL (see [`validation/README.md`](validation/README.md) for the full table and how to reproduce it). Every rule passes approved oral drugs at a higher rate than approved drugs given by injection, which is the behaviour the rules are meant to have:

| Rule | Oral pass | Parenteral only | Odds ratio | Fisher p |
|---|---|---|---|---|
| Lipinski | 87.2% | 74.8% | 2.30 | 9.2e-13 |
| Veber | 77.4% | 56.3% | 2.66 | 1.4e-23 |
| Ghose | 44.0% | 23.5% | 2.55 | 7.6e-21 |
| Egan | 74.2% | 55.3% | 2.32 | 2.9e-18 |
| Lead-likeness | 12.9% | 6.6% | 2.10 | 6.5e-06 |

Median QED is 0.548 for oral drugs against 0.351 for parenteral-only drugs (Mann-Whitney p = 3.1e-41). This validates the rule implementations, not the ADMET flags, which remain unvalidated heuristics.

```bash
pip install ".[validation]"
python validation/fetch_chembl_approved.py    # downloads into data/public/
python validation/benchmark_chembl.py
```

## Modules

| Module | Contents | Basis |
|---|---|---|
| `molecular_descriptors` | MW, logP, HBD, HBA, TPSA, rotatable bonds, aromatic rings, Fsp3, molar refractivity, QED, Morgan fingerprints, Tanimoto similarity | RDKit implementations |
| `druglikeness_filters` | Lipinski, Veber, Ghose, Egan, lead-likeness, a simple BBB category | Published thresholds (cited in the code) |
| `synthetic_accessibility` | SA score plus descriptive ring, stereo, size, spiro and bridgehead terms | Ertl and Schuffenhauer reference implementation in RDKit Contrib |
| `admet_flags` | Qualitative absorption, distribution, metabolism, excretion and hERG flags; PAINS and Brenk alerts | Heuristics (flags); RDKit FilterCatalog (alerts) |
| `lead_optimizer` | Property issues and suggested directions of change | Rules of thumb (Gleeson 2008; Johnson et al. 2009) |

## Testing

```bash
pip install ".[test]"
python -m pytest
```

The tests check descriptor values against independent RDKit calls, rule outcomes for molecules that sit on either side of each threshold, agreement of the SA score with the RDKit reference implementation, detection of a known PAINS motif, handling of invalid SMILES, and that every example and validation script runs. The two ChEMBL scripts are skipped unless the download is already present. They run on Linux, macOS and Windows for every push.

## Contributing and support

Bug reports, questions and pull requests are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md). Please use [GitHub Issues](https://github.com/Oluwaseun-O-Ajayi/drugability-toolkit/issues); the author aims to respond within two weeks.

## Citation

If you use the toolkit, please cite the archived software (see `CITATION.cff`):

Ajayi, O. O. (2026). *Drugability Toolkit*. Zenodo. https://doi.org/10.5281/zenodo.21652623

## License

MIT. See [LICENSE](LICENSE).
