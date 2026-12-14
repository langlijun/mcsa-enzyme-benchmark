"""Public benchmark metadata and self-contained repository data checks."""
import csv
import hashlib
import json
from pathlib import Path
import re
import unittest

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class PublicMetadataTests(unittest.TestCase):
    def setUp(self):
        self.manifest = read(ROOT / 'benchmark/manifest.json')
        self.catalog = read(ROOT / 'src/mcsa_benchmark/data/catalog.json')

    def test_twenty_task_inputs_and_fastas_match_frozen_definitions(self):
        self.assertEqual(len(self.catalog), 20)
        for entry in self.catalog:
            code = entry['code']
            def_path = ROOT / 'src/mcsa_benchmark/data' / f'{code}.json'
            task_path = ROOT / 'benchmark/tasks' / code / 'task_input.json'
            fasta_path = ROOT / 'benchmark/tasks' / code / 'protein.fasta'
            self.assertTrue(def_path.is_file(), code)
            self.assertTrue(task_path.is_file(), code)
            self.assertTrue(fasta_path.is_file(), code)
            self.assertEqual(sha(def_path), entry['config_sha256'], code)
            definition = read(def_path)
            task = read(task_path)
            self.assertEqual(task['frozen_definition_sha256'], entry['config_sha256'], code)
            self.assertEqual(task['protein_copies'], definition['protein_copies'], code)
            self.assertEqual(task['protein_sequence'], definition['protein_sequence'], code)
            fasta = fasta_path.read_text(encoding='utf-8')
            sequence = ''.join(s for s in fasta.splitlines() if not s.startswith('>'))
            self.assertEqual(sequence, definition['protein_sequence'], code)

    def test_site_count_summary(self):
        self.assertEqual(
            self.manifest['site_counts'],
            {'single_site': 8, 'two_site': 8, 'three_to_six_site': 4},
        )
        self.assertEqual(sum(self.manifest['site_counts'].values()), 20)

    def test_information_support_is_clean_english_and_complete(self):
        raw = (ROOT / 'benchmark/information_support20.json').read_text(encoding='utf-8')
        self.assertIsNone(re.search(r'[\u4e00-\u9fff]', raw))
        support = json.loads(raw)
        self.assertEqual({r['case'] for r in support['entries']}, {c['code'] for c in self.catalog})
        self.assertFalse(support['training_membership_confirmed'])
        self.assertTrue(support['raw_msa_rows_are_not_Neff'])

    def test_baseline_counts(self):
        with (ROOT / 'benchmark/baseline_counts.csv').open(newline='', encoding='utf-8') as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 80)
        self.assertEqual(len({(r['case'], r['model']) for r in rows}), 80)
        totals = [0, 0, 0]
        for r in rows:
            m, g, j = [int(r[k]) for k in ['mechanism_pass', 'general_pass', 'joint_pass']]
            self.assertTrue(0 <= j <= min(m, g) <= 5)
            self.assertEqual(int(r['samples']), 5)
            totals = [x + y for x, y in zip(totals, [m, g, j])]
        self.assertEqual(totals, [176, 162, 90])

    def test_manifest_hashes(self):
        for relative, expected in self.manifest['files'].items():
            self.assertEqual(sha(ROOT / relative), expected, relative)
        self.assertTrue(self.manifest['coordinate_files_included'])
        summary = read(ROOT / 'benchmark/baseline_summary.json')
        self.assertEqual(summary['source_counts_sha256'], sha(ROOT / 'benchmark/baseline_counts.csv'))
        lock = read(ROOT / 'src/mcsa_benchmark/data/criteria_lock.json')
        self.assertEqual(lock['primary400_manifest_sha256'], sha(ROOT / 'benchmark/prediction_manifest400.json'))

    def test_prediction_data_are_repository_local(self):
        from mcsa_benchmark.panel import validate_manifest

        path = ROOT / self.manifest['coordinate_manifest']
        rows = read(path)
        self.assertEqual(len(validate_manifest(rows, ROOT)), 400)
        self.assertEqual(len({r['code'] for r in rows}), 20)
        self.assertFalse(self.manifest['external_dataset_required'])
        for row in rows:
            self.assertTrue(row['input_file'].startswith('benchmark/predictions/'))
            self.assertTrue(row['task_input_file'].startswith('benchmark/tasks/'))
            self.assertEqual(sha(ROOT / row['task_input_file']), row['task_input_sha256'])

    def test_public_files_do_not_include_local_paths(self):
        for relative in self.manifest['files']:
            text = (ROOT / relative).read_text(encoding='utf-8')
            self.assertNotIn('/Users/', text)
            self.assertNotIn('/data/node', text)
            self.assertNotIn('/home/lijun', text)


if __name__ == '__main__':
    unittest.main()
