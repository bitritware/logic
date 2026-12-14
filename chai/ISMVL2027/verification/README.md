# ISMVL 2027 — Chai verification package

Code and data that accompany *Chai: A Signed Three-Valued Algebra from Parameterized Boolean Negation*. This verification package is part of the versioned archive in `chai/ISMVL2027/`.

Every value in the manuscript that comes from a finite computation is traceable to the scripts or result files listed below. The mathematical proofs in the paper remain the basis for the arbitrary-arity claims; finite checks provide supporting evidence and reproducibility.

## What is checked

On \(D=\{-1,0,+1\}\), the package checks, by exhaustive computation or explicit terms:

- the parity lemma, polarization identity \(\mathrm{AND}=\mathrm{DIF}(\mathrm{OR},\mathrm{XOR})\), and involution \((\mathrm{SYN},\mathrm{DIF})\);
- explicit terms for indicators, \(k_c\), MAG, and the connectives listed in the manuscript;
- generation of all 6,561 binary zero-fixing functions by the five binary primitives, with additional higher-arity checks;
- generation of all 81 odd binary functions by DIF;
- the classification of all 127 nonempty subsets of the seven primitives: 40 are complete without nullary constants and 95 when \(-1,0,+1\) are available as nullary operations;
- independent classification checks, certificates of incompleteness, and regression checks under alternative signatures;
- the difference lift, 2,862 orbits, T9ID words, and terms for the 27 unary functions;
- quarter-turn, folding, congruence, Boolean restriction, set identities, sign-rule, constants-case, and XY3/G3 checks, including negative controls;
- the three-slice C9 construction and the printed truth tables.

## Requirements

Python 3.10 or newer and NumPy 1.26 or newer. Install dependencies with:

```sh
python3 -m pip install -r requirements.txt
```

The result files record the environment in which the stored runs were produced. Environment details may differ on another machine; compare the substantive results and assertion outcomes rather than expecting byte-identical result files.

## Running

Run the standard verification suite:

```sh
sh run_all.sh
```

Run the longer exhaustive closure calculations:

```sh
sh run_all.sh --full
```

The default run uses the previously generated exhaustive closure results shipped with this archive. The `--full` option recomputes the five exhaustive binary closures. The six `results_consts_*.json` files preserve the corresponding computations with nullary constants; their generation is described in the scripts and result logs.

A successful run ends with the corresponding all-passed status. Each script stops at its first failed assertion.

## Important files

| File | Purpose |
|---|---|
| `chai_checker.py` | Main checker for terms, closures, and generation results |
| `classification_table.py` | Classification of all 127 subsets by two methods |
| `classification_127.csv` | Per-subset classification and certificate/reason |
| `independent_free_constants.py` | Independent 40/95 classification check with constants |
| `independent_check.py` | Independent reimplementation of terms and unary-function catalogue |
| `check_c9_chain.py` | Polarization, difference lift, G3, and C9 checks |
| `verify_direction_rotation.py` | Rotation, folding, sign-rule, constants, orbit, and XY3/G3 checks |
| `chai_verify_v1_increments.py` | 123 checks added for the current manuscript version |
| `make_supplement.py` | Generates the supplementary LaTeX source from the stored results |
| `results*.json`, `results*.md`, `*.log` | Machine-readable results and run records |
| `SHA256SUMS` | Checksums of the verification package files |

Check the files from this directory with:

```sh
sha256sum -c SHA256SUMS
```

## Conventions

- Tree size of a term counts operator nodes, including repeated subterms.
- Ties between minimal terms are broken by the lexicographically smallest printed term.
- The prefix `0t` marks a ternary literal; digits 0, 1, 2 represent 0, +1, -1.

## Rights and citation

The project-level license and citation files are one directory above this archive: [`../../LICENSE`](../../LICENSE) and [`../../CITATION.cff`](../../CITATION.cff).

The repository includes an Apache-2.0 license declaration for the software package. The manuscript and supplementary publication files contain their own copyright or publisher notices. Do not assume that the software license overrides those notices or grants reuse rights for the publication documents; confirm the applicable scope before redistribution.
