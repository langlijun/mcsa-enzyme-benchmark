# Batch evaluation

## Reproduce Table S3

After [installation](../README.md#install), run the command below from the repository root. The output directory must be new.

```bash
mcsa-benchmark-panel --manifest benchmark/prediction_manifest400.json --data-root . --output results/benchmark20
```

The [manifest](../benchmark/prediction_manifest400.json) contains 400 local paths and file checksums. The evaluator measures each structure directly. Compare the 80 groups in `case_models.json` to [baseline_counts.csv](../benchmark/baseline_counts.csv), matching `code` to `case` and using the same `model`.

| Output | Contents |
| --- | --- |
| `summary.json` | Counts for each stage across all samples |
| `case_models.json` | Counts, Top1 and Best of 5 for each task and model |
| `samples.json` | Status, failure labels and rank per sample |
| `samples/`, `full_results.json` | Detailed measurements, atom correspondences and criteria |
| `manifest.json` | Input paths, ranks and checksums for this run |

A joint pass requires both stages to pass in the same sample. Top1 uses `native_rank = 1`. Best of 5 requires at least one passing sample in the group. If none passes and a sample has a technical error, that group's Best of 5 status is `ERROR`. A geometric failure returns a valid result. An evaluation error or a difference from a supplied reference returns exit code 2.

## Score new predictions

Use a JSON array with five records per task and model. Each record needs a unique sample key, a task code, a model name, a sample number, a rank from 1 to 5, a path relative to `--data-root`, and the SHA-256 digest of that file. See the [included manifest](../benchmark/prediction_manifest400.json) for a complete example. Use each rank exactly once per group.

For 2GSA, set `atom_profile` to the actual naming convention. Use the [single-structure interface](inputs.md) for custom atom or site maps.

```bash
mcsa-benchmark-panel --manifest panel.json --data-root ./predictions --output results/new
```

## Check reproducibility

Run the automated tests with `python tools/run_tests.py`. Tests requiring external perturbation fixtures are listed as skipped when these fixtures are unavailable.

To compare two runs on the same files and configurations, supply the first run's `full_results.json` with `--baseline`. The comparison covers the stage results, measurements, atom mapping, input status and hashes. Local paths and software metadata are excluded.
