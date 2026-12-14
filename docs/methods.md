# Evaluation criteria

Each [task](cases.md) defines the enzyme assembly, chemical state, reactant copies, atom roles and catalytic step. The evaluator checks the supplied structure against that definition and assigns the occupied sites before measuring geometry. Equivalent atoms can be interchanged only within the chemical groups defined for the task.

## Mechanism

The task specifies which distances, angles, orientations, catalytic contacts and metal coordination distances enter the assessment. A coupled distance and angle must refer to the same atoms. When a task requires several sites, all required sites must satisfy its criteria within one prediction. Additional measurements marked as diagnostic do not determine the pass status.

## Physical validity

The general stage evaluates the molecular graph, stereochemistry, bond and angle geometry, nonbonded distances, planarity, clashes, volume overlap and protein proximity where applicable. The [shared policy](../src/mcsa_benchmark/data/general_policy.json) defines the numerical limits. The structural checks are adapted for enzyme–reactant complexes and do not include an energy score.

A nonmetal intermolecular contact fails at a distance strictly below 0.75 times the sum of the two van der Waals radii. This applies to reacting atoms as well. For 2GSA, the report also identifies contacts involving the reacting pair. Metal coordination is evaluated under the applicable task criteria. General validity has no separate metal-distance lower cutoff.

The case definitions describe additional checks for modified residues and cofactors. For example, 1ET0 includes nonlocal contacts between the covalently linked PLP–Lys residue and the rest of the protein.

## Reading the results

- `PASS` means all required checks in the stage passed.
- `FAIL` records an unmet criterion or a composition mismatch.
- `ERROR` identifies a technical problem that prevented evaluation.
- `NOT_RUN` means the stage was not requested.

A joint pass requires a mechanism pass and a general pass for the same structure. A prediction can have several failure labels. Count the status once per prediction and use the reported measurements to interpret individual failures.

## Scope

These tasks were developed retrospectively, with existing predictions available for inspection. The definitions identify literature evidence and the numerical tolerances used for evaluation. These tolerances are operational criteria. A passing structure alone cannot establish a protonation state, a transition state, a complete reaction pathway or experimental activity. Training-set independence has not been established.
