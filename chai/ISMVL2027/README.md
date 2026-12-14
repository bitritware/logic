# Chai — ISMVL 2027 submission archive

This directory preserves the Chai manuscript package prepared for the **2027 IEEE International Symposium on Multiple-Valued Logic (ISMVL 2027)**.

It is deliberately separated from the long-term Chai project root. The root directory may receive later research, papers, or extensions; this directory records the ISMVL 2027 manuscript version and its associated verification materials.

**Archive scope:** manuscript v1 and its supplementary/verification package. This is a submission archive, not a statement that the paper has been accepted or published.

## 1. Manuscript and supplementary material

| File | Description |
|---|---|
| [`paper/chai_ismvl2027_v1.pdf`](paper/chai_ismvl2027_v1.pdf) | Main manuscript, 6 pages |
| [`paper/chai_ismvl2027_v1.tex`](paper/chai_ismvl2027_v1.tex) | IEEEtran LaTeX source of the main manuscript |
| [`paper/chai_ismvl2027_v1_supplement.pdf`](paper/chai_ismvl2027_v1_supplement.pdf) | Supplementary material, 16 pages |
| [`paper/chai_ismvl2027_v1_supplement.tex`](paper/chai_ismvl2027_v1_supplement.tex) | Archived LaTeX source of the supplementary material |

The supplement contains detailed truth tables, algebraic laws, explicit term catalogues, generation and closure data, the classification of the 127 nonempty subsets, verification maps, and the XY3/G3 symbol tables.

## 2. Verification package

The [`verification/`](verification/) directory contains the scripts, machine-readable results, logs, classification tables, generated catalogues, and checksums that accompany the manuscript.

### Quick verification

Requirements: Python 3.10 or newer and NumPy 1.26 or newer.

From the repository root:

```sh
cd chai/ISMVL2027/verification
python3 -m pip install -r requirements.txt
sh run_all.sh
```

The scripts stop on a failed assertion. A successful run reports the assertions/checks as passed.

### Full closure regeneration

The default run uses the shipped results for the longer exhaustive closures. To recompute the five exhaustive binary closures and regenerate their result files, run:

```sh
sh run_all.sh --full
```

The full closure computations take longer than the default checks. The separate constants cases are represented by the shipped `results_consts_*.json` files and are documented in the verification README.

### Where the principal claims are checked

| Manuscript result | Verification material |
|---|---|
| Primitive definitions, truth tables, and polarization \(\mathrm{AND}=\mathrm{DIF}(\mathrm{OR},\mathrm{XOR})\) | `chai_verify_v1_increments.py`, `check_additions.py`, `results.json` |
| Generation of zero-fixing, odd, and Boolean-preserving functions | `chai_checker.py`, `chai_verify_v1_increments.py` |
| Classification of all 127 nonempty subsets; 40 complete without nullary constants and 95 with constants | `classification_table.py`, `independent_free_constants.py`, `classification_127.csv` |
| Difference lift, G3/C9 chain, and T9ID words | `check_c9_chain.py`, `check_additions.py` |
| Quarter-turn, folding, orbit, and XY3/G3 results | `verify_direction_rotation.py`, `direction_rotation_results.json` |
| Version-specific checks | `chai_verify_v1_increments.py`, `chaiv1_increments_results.json` |

The scripts provide finite computational checks and reproducibility evidence. They support, but do not replace, the arbitrary-arity mathematical proofs in the manuscript.

## 3. Directory layout

```
ISMVL2027/
├── README.md
├── paper/
│   ├── chai_ismvl2027_v1.pdf
│   ├── chai_ismvl2027_v1.tex
│   ├── chai_ismvl2027_v1_supplement.pdf
│   └── chai_ismvl2027_v1_supplement.tex
└── verification/
    ├── README.md
    ├── run_all.sh
    ├── *.py
    ├── *.json / *.md / *.csv / *.log
    └── SHA256SUMS
```

## 4. Reproducibility and archive policy

- `results.json`, `results_consts_*.json`, and the associated logs are preserved with this package.
- A default run does not recompute every long exhaustive closure. Use `sh run_all.sh --full` when a full regeneration is required.
- Check file integrity from the verification directory with `sha256sum -c SHA256SUMS`.
- `verification/make_supplement.py` generates the supplementary LaTeX source in `verification/`; the matching source and compiled PDF are also kept in `paper/` as the publication archive copy. After regenerating the supplement, review and synchronize the archived `paper/` copies deliberately.
- Changes made after the ISMVL 2027 submission snapshot should be recorded as a clearly identified revision or a separate release. Do not silently replace this archive with material from a later Chai project.

## 5. Citation and rights

The project-level citation metadata is in [`../CITATION.cff`](../CITATION.cff). For code and verification data, see the project [`../LICENSE`](../LICENSE). The manuscript and supplementary files contain their own copyright or publisher notices; reuse of those publication documents must follow the applicable notices and publisher terms.
