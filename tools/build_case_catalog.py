"""Generate navigation from packaged definitions, without copying result tables."""
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
data = root/'src/mcsa_benchmark/data'
catalog = json.loads((data/'catalog.json').read_text())
lines = ['# Task catalog', '',
         'Each task links to its molecular definition, geometric criteria, evidence and evaluation code.', '',
         'The input definition specifies both the protein assembly and the number of ligand copies.', '',
         '| Case | M-CSA | Net-reaction family | Protein copies | Definition | Evaluator |',
         '| --- | --- | --- | ---: | --- | --- |']
for case in catalog:
    filename = case['config_file']
    definition = json.loads((data/filename).read_text())
    module = definition['mechanism_type']
    from_name = module
    source = root/f'src/mcsa_benchmark/mechanisms/{from_name}.py'
    assert source.exists(), source
    lines.append(f"| {case['code']} | [{case['case_id'].split('_')[0]}]({case['mcsa_url']}) | "
                 f"`{case['family_id']}` | {case['protein_copies']} | "
                 f"[JSON](../src/mcsa_benchmark/data/{filename}) | "
                 f"[source](../src/mcsa_benchmark/mechanisms/{from_name}.py) |")
lines += ['', '## File integrity', '',
          'The [criteria manifest](../src/mcsa_benchmark/data/criteria_lock.json) records SHA-256 digests '
          'for the 20 case definitions, the shared policy and the [prediction manifest](../benchmark/prediction_manifest400.json). '
          'See the [data policy](data_policy.md) for terms of use.', '']
(root/'docs/cases.md').write_text('\n'.join(lines), encoding='utf-8')
print(f'Generated {len(catalog)} case entries.')

