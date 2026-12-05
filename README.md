# LeishBench

A leakage-controlled benchmark for antileishmanial bioactivity prediction, and
an audit of what published numbers owe to the evaluation protocol rather than
to the model.

**The protocol document is the specification.** This repository implements it.
Where code and protocol disagree, the protocol wins and the code is a bug.

## What this is not

It does not discover drugs, screen libraries, or propose candidate compounds.
No hit list is produced. The claim is about measurement, not chemistry.

## Install

```bash
pip install -r requirements.txt
```

## Run

```bash
python -m leishbench.pull_chembl --limit 200      # smoke test first
python -m leishbench.pull_chembl                  # full pull, version pinned
python -m leishbench.pull_pubchem --aids 1063 1258

python -m leishbench.cli build      # standardise + label  -> data/interim/rows.jsonl
python -m leishbench.cli splits     # R / S / A x 5 seeds  -> data/splits/*.json
python -m leishbench.cli audit      # leakage report       -> reports/leakage.json
```

The pull scripts have **not** been run against the live APIs yet; everything
downstream of them is tested on synthetic data (`pytest tests`).

## Layout

| path | what |
| --- | --- |
| `config.yaml` | every frozen parameter; changes belong in `reports/deviations.md` |
| `src/leishbench/standardize.py` | protocol section 3 — seven steps, attrition counted |
| `src/leishbench/stage.py` | protocol section 4 — parasite stage from assay text |
| `src/leishbench/label.py` | protocol section 4 — tasks, thresholds, conflict rules |
| `src/leishbench/splits.py` | protocol section 6 — regimes R, S, A |
| `src/leishbench/leakage.py` | protocol section 5 — layers L1–L4, novelty tiers |
| `reports/` | attrition, conflicts, stage assignment, splits, leakage |

## Decisions worth knowing before reading the code

- **Metal compounds are kept.** Antimonials and other metal entities bypass
  salt stripping, neutralisation and the single-fragment rule, and are flagged
  `has_metal`. Alkali and alkaline-earth cations are counterions and are
  stripped normally. RDKit's `SaltRemover` strips the *organic* part of an
  antimony tartrate and leaves a bare `[Sb+3]`; that is why the bypass exists.
- **ECFP fingerprints represent coordination bonds poorly.** Results are
  reported with and without the metal stratum. That is a reason to show the
  stratum separately, not a reason to delete it.
- **An unassignable parasite stage becomes `unknown`** and is excluded from the
  dose-response tasks rather than guessed into one.
- **Regime T (temporal) is deferred** until the publication-year distribution is
  published; fixing a cutoff year by guess is the same defect this work audits.

## Tests

```bash
PYTHONPATH=src python -m pytest tests -q
```

One test asserts that a scaffold split lowers train-test similarity against a
random split. If that ever fails, the splitter is broken, not the premise.
