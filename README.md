# M-CSA Enzyme Benchmark

[中文说明](README_zh.md) · [Task catalog](docs/cases.md) · [Scoring criteria](docs/methods.md) · [Input format](docs/inputs.md)

This repository provides a mechanism-informed benchmark for evaluating predicted enzyme–reactant complexes. It includes 20 tasks from the Mechanism and Catalytic Site Atlas (M-CSA), a Python evaluator and 400 baseline predictions from AlphaFold 3, Boltz-2, Chai-1 and Protenix.

## Installation

Run these commands from the repository root with Python 3.12.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install .
```

On Windows, activate the environment with `.venv\Scripts\activate`.

## Benchmark tasks

The [20 tasks](docs/cases.md) span six reaction classes. Each [task definition](benchmark/tasks) specifies the protein assembly, reactants and copy numbers for a catalytic step. The evaluator scores existing structures in mmCIF format.

| Assessment | What constitutes a pass? |
| --- | --- |
| Mechanism | The structure satisfies the geometric criteria for the specified catalytic step at all required sites. |
| General | The structure passes the physical validity checks, including stereochemistry, bond geometry and steric contacts. |
| Joint | The same structure passes both assessments. |

The two assessments are independent. A pass describes the geometry of a structure and does not establish enzyme activity. See [methods and scope](docs/methods.md).

## Evaluation

Inspect the criteria for a task and score one of the included predictions.

```bash
mcsa-benchmark list-cases
mcsa-benchmark criteria --case 1L7N
mcsa-benchmark evaluate benchmark/predictions/1L7N/M0727_1L7N__AF3__s0.cif --case 1L7N --stage all --json results/1L7N.json
```

To evaluate your own prediction, supply its path and the matching task code. See the [atom mapping guide](docs/inputs.md) for naming conventions, including the required profile or atom map for 2GSA. For multiple predictions, use the [batch format](docs/reproduction.md).

## Reproduce Table S3

The [sample manifest](benchmark/prediction_manifest400.json) lists five predictions per model and task, with file paths, confidence scores and ranks. All 400 structures are included. Run the following command with a new output directory.

```bash
mcsa-benchmark-panel --manifest benchmark/prediction_manifest400.json --data-root . --output results/benchmark20
```

Across 400 predictions, **176** pass the mechanism checks, **162** pass the general checks and **90** pass both. Compare the files in `results/benchmark20/` with the references below.

| Output | Reference |
| --- | --- |
| `summary.json` | [Overall counts](benchmark/baseline_summary.json) |
| `case_models.json` | [Counts for the 80 task–model combinations](benchmark/baseline_counts.csv) |

The evaluator also reports **Top1** for the model's highest-ranked prediction and **Best of 5** for whether at least one of the five predictions passes each assessment.

## Citation and license

The companion 200-case dataset for Zenodo contains model-specific inputs and 4,000 predicted structures. The 20 tasks here share the same case identifiers and prediction files. See [data and citation](docs/publication.md).

The [MIT license](LICENSE) covers the original code and documentation. See the [third-party notices](THIRD_PARTY_NOTICES.md) for other materials, including AlphaFold 3 outputs.
