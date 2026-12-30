# Changelog

## 1.2.0 (2026-12)

### Added
- `validation/fetch_chembl_approved.py` and `validation/benchmark_chembl.py`: the drug-likeness rules are now benchmarked against the 3,311 approved small molecules in ChEMBL instead of ten hand-picked drugs. Every rule passes approved oral drugs at a higher rate than approved drugs given by injection (odds ratios 2.1 to 2.7, Fisher p below 1e-5 throughout), and median QED is 0.548 against 0.351 (Mann-Whitney p = 3.1e-41). Figures and tables are written to `validation/`.
- A `validation` extra (`pip install ".[validation]"`) that adds scipy for those statistical tests.

### Changed
- `validation/benchmark_fda_drugs.py` no longer reports its ten-drug pass rate as a figure for approved drugs in general; it states the basis and points to the ChEMBL benchmark. The headline claim of version 1.1 ("90% of FDA-approved drugs pass Lipinski's RO5") came from those ten molecules; the measured rate across approved small molecules is 85.7%, and 87.2% among the oral ones.
- The ChEMBL set is downloaded into `data/public/` rather than bundled, because ChEMBL data is CC BY-SA 3.0 and this package is MIT.

## 1.1.1 (2026-10)

### Changed
- Paper: added an AI usage disclosure.

## 1.1.0 (2026-10)

### Fixed
- The synthetic accessibility score now uses the Ertl and Schuffenhauer reference implementation distributed with RDKit. Version 1.0 computed a different, author-defined complexity score while describing it as the published method; the two correlated poorly (Spearman 0.14 on the 1,128 compounds of the ESOL data set). The former complexity terms are still reported, labelled as descriptive and not part of the score.
- `validation/benchmark_fda_drugs.py` no longer fails with a syntax error.
- The SMILES labelled propranolol in `validation/validate_lipinski.py` encoded pindolol; corrected.
- `data/test_molecules.smi` was empty; it now holds nine molecules whose SMILES were checked against their molecular formulas (the mescaline, limonene and anthracene entries in the earlier draft were incorrect).
- Example and validation scripts now write their outputs next to themselves and run from any working directory.

### Changed
- Code moved into an installable `drugability_toolkit` package (`pip install .`).
- `admet_predictor` renamed `admet_flags` (`ADMETFlags`; `ADMETPredictor` remains as an alias). Outputs are qualitative categories labelled as heuristics; invented numeric values (for example, a fixed "HIA score" of 90, 70 or 30) and references that did not describe the implemented rules were removed. Mutagenicity, previously always reported as "Low Risk", is now reported as "Not assessed".
- Unsourced bioavailability and approval-year labels removed from the bundled drug data, together with the conclusion drawn from them.
- Unused dependencies (scikit-learn, SciPy) removed.

### Added
- PAINS and Brenk structural alerts from the RDKit FilterCatalog.
- Test suite and continuous integration on Linux, macOS and Windows; `CONTRIBUTING.md`.


## Version 1.0.0

### Features

- Molecular descriptor calculation
- Drug-likeness filters
- ADMET property assessment
- Synthetic accessibility scoring
- Lead assessment guidance
- Batch screening workflows

### Validation

- Demonstration-scale FDA-approved drug analysis
- Lipinski Rule of Five validation examples
- Beyond Rule of Five demonstration examples

### Documentation

- Added publication manuscript
- Added citation metadata
- Added repository documentation improvements
