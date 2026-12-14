# Inputs and atom correspondence

Use the four-character task code to find `benchmark/tasks/<code>/`. The sequence is in `protein.fasta`. The assembly, copy numbers, ligand structures and other molecular requirements are in `task_input.json`. Refer to the [task catalog](cases.md) for the full definition. A single PDB identifier alone does not specify the reactant state.

For a new prediction, supply an mmCIF file matching the task. Inspect the criteria and evaluate a file with the command line or Python API.

```bash
mcsa-benchmark criteria --case 1L7N
mcsa-benchmark evaluate prediction.cif --case 1L7N --stage all --json result.json --csv result.csv
```

```python
from mcsa_benchmark import evaluate

result = evaluate("prediction.cif", "1L7N")
print(result["mechanism_status"], result["general_status"], result["joint_status"])
```

The Python function returns one result. The CLI stores results in the `evaluations` array with a separate summary. The `--stage` option accepts `mechanism`, `general` or `all`.

## Atom mapping

Use an explicit map when atom names differ from the supported naming conventions. Export the mapping of a known structure, then update the identifiers to match the new structure before using the map.

```bash
mcsa-benchmark evaluate known.cif --case 1L7N --export-map atom_map.json
mcsa-benchmark evaluate renamed.cif --case 1L7N --atom-map atom_map.json --json result.json
```

Configuration atom indices are zero-based positions in the input molecular graph. Match atoms by identity and connectivity. Choosing the closest pair of reactive atoms can change the assessment.

For 2GSA, provide a complete atom map or an atom naming profile matching the file (`AF3`, `Boltz2`, `Chai1` or `Protenix`).

```bash
mcsa-benchmark evaluate benchmark/predictions/2GSA/M0195_2GSA__Protenix__s0.cif --case 2GSA --atom-profile Protenix
```

For 1LDM, the task specifies a tetramer with four NAD/lactate pairs. The optional `--site-map` accepts an independently established site assignment for this task. The diagnostic controls `1KQP_ONE_SET` and `5ICD_ONE_SET` are outside the 20-task baseline.
