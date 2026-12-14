# Data and citation

The [20 tasks](cases.md) cover six reaction classes and 14 subclasses. Eight tasks have one occupied site, eight have two, and four have three to six. Each task has a model-independent input definition and a set of geometric criteria.

The repository contains the 400 structures evaluated in Table S3, with five predictions per model and task. The [baseline table](../benchmark/baseline_counts.csv) reports counts out of five. Across all predictions, 176 pass the mechanistic checks, 162 pass physical validity and 90 pass both on the same structure.

## Matching a prediction to the 200-case dataset

Find the [sample record](../benchmark/prediction_manifest400.json) by `case_id`, `model` and `sample`. The same three fields identify the corresponding structure in `Main200_Dataset/outputs/manifest.json`. Use the full case identifier because a PDB entry can correspond to more than one M-CSA task.

The record's `input_file` points to the prediction inside this repository. The `task_input_file` points to its molecular definition. Both paths start at the repository root. The [input context](../benchmark/information_support20.json) gives alignment, template and reference information. Its `AF3_input_file` paths start at the Zenodo dataset root.

## Citation

Please cite the accompanying paper and identify the version of this evaluator or its Git commit. Cite the Zenodo dataset version when using its inputs or predictions. For model-specific attribution and terms, see the [third-party notices](../THIRD_PARTY_NOTICES.md).
