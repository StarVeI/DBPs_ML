# DBPs-ML R1

**Precursor chemistry reveals distinct priorities for disinfection by-product control**

Hao-Lin Yang, Yu-Qi Wang, Jian-Yun Lu, Long-Jie Cheng, Ai-Jie Wang and Hong-Cheng Wang.
Hao-Lin Yang and Yu-Qi Wang contributed equally. Hong-Cheng Wang is the corresponding author.

## Overview & Evidence Scope

The study asks how precursor structure and reaction conditions shape disinfection by-product (DBP) formation, and when targeting intact molecules can improve both molar burden and cytotoxicity outcomes.
The formation library comprises 9,356 qualified responses, 316 canonical precursors and 20 DBP endpoints from 94 publications. The independent treatment synthesis comprises 7,929 endpoint-specific records from 73 publications across seven process families.
The manuscript, Supplementary Information and Supplementary Tables describe the evidence libraries. This release provides frozen inference, compact derived evidence, reproducibility checks and the companion explorer.

## Repository Architecture

```text
DBPs_ML/
├── README.md, LICENSE, CITATION.cff, DATA_LICENSES.md, requirements.txt
├── src/
│   ├── formation_predict.py       # Canonicalization, features, endpoint routing and prediction
│   ├── learning.py                # Compatibility class for the archived inference objects
│   ├── reproduce_key_tables.py     # Saved-value checks and optional two-route inference
│   ├── allocation_optimize.py     # Discrete whole-molecule allocation
│   └── treatment_decision.py      # Portfolio filtering and evidence-based tuning
├── models/
│   ├── model_manifest.json        # Schema, endpoint membership, input ranges and SHA-256 digests
│   └── prev20_frozen/              # 20 Tweedie and 20 Extra Trees seed-42 objects
├── data/
│   ├── endpoint_dictionary.csv    # Product identities, molar masses and compatible CHO LC50
│   ├── Fig4_Strategy_C310_All27.csv
│   ├── Fig5_Treatment_Summary/
│   │   ├── Metrics.csv
│   │   ├── Fig5_Property_Support.csv
│   │   ├── Fig5_Observed_Property_Directions.csv
│   │   ├── Fig5d_All72_L02_Age_EBCT.csv
│   │   ├── Same_Target_Curves_All210.csv
│   │   └── Table_S148a_GB_Three_Settings.csv
│   ├── Validation_120k_Anonymized.csv
│   ├── Treatment_Demo_Scenarios.csv, Treatment_Demo_Responses.csv
│   └── Treatment_Rules.csv
├── tests/test_treatment_decision.py
└── docs/
    ├── .nojekyll, index.html, style.css, app.js  # Static site shell and saved-evidence controls
    ├── predictor.js, predictor-engine.js      # Predictor interface and numerical tree traversal
    ├── precursors.json, tweedie_trees.json     # Public graph descriptors and packed trees
    ├── demo.json, results.json, chemistry.json # Derived evidence and synthetic examples
    └── validation_species.json               # Four anonymous scenario means per product
```

The Fig. 4 table contains saved strategy outcomes. The six Fig. 5 tables record held-out metrics, support and direction of property associations, BAC contact-time responses, protection curves, and three allocation settings.
The treatment demo CSVs supply synthetic mixtures and their saved responses. The validation CSV stores aggregate moments and ranges for four anonymous regimes under two below-detection policies.

## Computational Modules

### 1. Dual-Route Formation Prediction (src/formation_predict.py)

```sh
python src/formation_predict.py --smiles "Oc1ccccc1" --disinfectant chlorine --precursor-mg-l 5 --ph 7 --time-h 24 --available-disinfectant 5 --temperature-c 20 --bromide-mg-l 0.008 --doc-mg-c-l 2 --ammonium 0.035 --endpoint TCM
```

Required arguments are `--smiles`, `--disinfectant {chlorine,chloramine,chlorine-dioxide}`, `--precursor-mg-l`, `--ph` and `--time-h`.
Optional reaction inputs are `--available-disinfectant`, `--doc-mg-c-l`, `--bromide-mg-l`, `--chloride-mg-l`, `--iodide-mg-l`, `--nitrate`, `--ammonium`, `--nitrite` and `--temperature-c`. The available disinfectant input follows the harmonized available-Cl₂ field.
Independent property inputs are `--pka`, `--solubility-g-l` and `--polarizability-a3`. Repeat `--endpoint` to select products or omit it to evaluate all 20.
The CLI standardizes the parent graph, builds 67 graph descriptors and combines them with supplied reaction and property inputs. Missing optional inputs remain missing in the input vector.
Each endpoint uses its Tweedie XGBoost object if the graph was in that endpoint's training set, or its Extra Trees object otherwise. Both routes load the frozen seed-42 artifact after checking its hash.
JSON reports `canonical_smiles` and per-endpoint `branch`, `known_precursor_for_endpoint`, `raw_mol_per_mol`, `yield_mol_per_mol` and the marginal-domain, missing-input and unavailable-bound fields.
Marginal range checks describe input coverage. They do not estimate predictive uncertainty or establish that a proposed disinfection condition is applicable.

### 2. Mechanistic & Key-Table Verification (src/reproduce_key_tables.py)

```sh
python src/reproduce_key_tables.py
python src/reproduce_key_tables.py --smoke-inference
```

The default command verifies saved tables, model hashes, selected arithmetic and the anonymized full-scale summaries. It completes within 10 seconds in the validated environment after installation.
The report provides counts, comparison statuses and `verified_seconds`. It verifies saved outputs rather than repeating study training, underlying experiments or DFT calculations.
The sole optional flag `--smoke-inference` adds actual TCM predictions on the frozen Tweedie and Extra Trees routes and prints a separate JSON result.

### 3. Intact-Molecule Allocation Optimization (src/allocation_optimize.py)

```sh
python src/allocation_optimize.py problem.json --carbon-cap 0.20 --protection product --objective balanced --seconds 60
```

`problem.json` is supplied by the caller and contains `endpoints`, `members` and a common `removal_fractions` grid from 0 to 1.
Each endpoint supplies its ID, C/N/Br atom counts and compatible CHO LC50, where available. Each member supplies its ID, initial molar concentration and atom counts, with one vector of molar yields per grid point.
The published elemental guard assumes free chlorine and no external inorganic nitrogen. An independently supplied shared inorganic bromide pool is counted once.
The options are `--carbon-cap` (default `0.20`), `--protection {product,group,none}`, `--objective {amount,potency,balanced,rec95}` and `--seconds` (per solve).
Results include solver status, chosen removal fractions, carbon used, product concentrations, B and T, uniform counterfactuals and post-solve inventory and protection checks.
The allocation module solves the supplied grid. Use the Fig. 4 CSV and Supplementary Tables for the manuscript's saved results.

### 4. Two-Level Treatment Decision Engine (src/treatment_decision.py & tests/)

```sh
python src/treatment_decision.py --archetype II --facilities COAG BIO PAC --scenario SYN_POLAR --metric worst --cap 0.5 --variant PRIOR
python -m pytest -q -p no:cacheprovider
```

`--archetype {I,II,III,IV}` selects a source-water class. `--facilities` accepts installed process families and can restrict the resulting portfolio.
`--scenario` selects a saved mixture. Use `--metric {mean,worst}`, `--cap` for the residual fraction and `--variant` for a saved response variant.
The output contains the Level 1 portfolio, Level 2 tuning windows and, when requested, the candidate menu and lowest qualifying PAC dose.
The tests exercise portfolio filters, residual protection, allocation constraints and two frozen model branches. Operating settings require local process and disinfection evidence.

## Online Interactive Platform

The [companion explorer](https://starvei.github.io/DBPs_ML/) runs in the browser without a prediction server. It offers six linked sections:

1. **Live Predictor** evaluates catalogued structures with 20 frozen Tweedie endpoint models. Every structure–endpoint pair is checked against training membership. The chart supports molar yield, concentration and CHO-weighted contributions. The B and T summaries cover scored, eligible endpoints and report the denominators.
2. **Formation** compares condition-held and precursor-held performance across endpoints, with endpoint-specific SHAP contributions and structural ablation context.
3. **Mechanism** links class-specific structural attribution to independent halophenol, DFT and kinetic evidence. The experimental and attribution views retain their respective evidence denominators.
4. **Prioritization** compares saved carbon-matched and protected allocation scenarios.
5. **Treatment** matches source-water classes to available process portfolios and explores unit-level tuning windows and candidate protection targets.
6. **Validation** compares anonymous full-scale S1–S4 scenario means, both as aggregate B and T and across 13 individually measured products, using two below-detection treatments.

The predictor fetches its model arrays on use and implements the frozen numerical splits and missing-value routes in JavaScript. Its 316 graph records carry descriptors and bits for endpoint membership.
Extra Trees runs through the local CLI when a graph is outside the catalogue or an endpoint has no training membership for that graph. The browser provides a command with the current inputs.
The data release contains public structural descriptors and scenario-level validation means. The prediction view omits underlying reaction yields and identifiable utility records.

Use a local web server to open the static site after copying the release:

```sh
python -m http.server 8000 --directory docs
```

Open [the local explorer](http://localhost:8000/). The page loads all of its assets from the same origin.

## Environment, Reproducibility, Privacy & Licensing

```sh
python -m venv .venv
# Activate the environment for your shell before installing the pinned dependencies.
python -m pip install -r requirements.txt
python src/reproduce_key_tables.py
python -m pytest -q -p no:cacheprovider
```

The inference objects and tests were validated in Python 3.11.7. The pinned `rdkit-pypi` distribution imports as `rdkit`.
Serialized artifacts can contain executable objects. Load only the released, hash-checked artifacts in a trusted environment.
Detailed plant configuration and utility operating records remain restricted under national drinking-water security requirements. See [DATA_LICENSES.md](DATA_LICENSES.md) for data terms and [LICENSE](LICENSE) for the MIT software licence.
For citation metadata and the author list, see [CITATION.cff](CITATION.cff).
