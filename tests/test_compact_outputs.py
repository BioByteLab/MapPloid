"""Public output and external-cache contracts, independent of model decisions."""
import csv
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import unittest

from mapploid import pipeline as p, reporting as r


class CompactOutputTests(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.out = self.root / 'result'
        self.enterContext(patch.dict(os.environ, {'MAPPLOID_CACHE_DIR': str(self.root / 'cache')}))

    def test_lock_is_external_exclusive_and_keeps_its_inode(self):
        with p.output_lock(self.out):
            self.assertEqual(list(self.out.iterdir()), [])
            lock = next((self.root / 'cache/locks').glob('*.lock'))
            inode = lock.stat().st_ino
            with self.assertRaisesRegex(RuntimeError, 'another MapPloid process'):
                with p.output_lock(self.out / '..' / 'result'):
                    self.fail('concurrent lock was acquired')
        with p.output_lock(self.out):
            self.assertEqual(lock.stat().st_ino, inode)

    def test_cache_inside_output_is_rejected_before_output_creation(self):
        with patch.dict(os.environ, {'MAPPLOID_CACHE_DIR': str(self.out / 'cache')}):
            with self.assertRaisesRegex(ValueError, 'outside the output'):
                with p.output_lock(self.out):
                    self.fail('cache inside output was accepted')
        self.assertFalse(self.out.exists())

    def test_missing_cache_does_not_overwrite_existing_results(self):
        self.out.mkdir()
        result = self.out / 'result.tsv'
        result.write_text('previous result\n')
        with p.output_lock(self.out), self.assertRaisesRegex(ValueError, 'new output directory'):
            p.run_request(self.out, {})
        self.assertEqual(result.read_text(), 'previous result\n')

    def test_completion_checks_external_record_and_chromosome_table(self):
        with p.output_lock(self.out):
            work = p.run_cache(self.out)
            record = {'output_schema': r.OUTPUT_SCHEMA, 'request': {}}
            p.atomic_json(work / 'run.json', record)
            table = self.out / 'chromosome_support.tsv'
            table.write_text('chrom\tsites\nchr1\t200\n')
            p.atomic_json(work / 'complete.json', p.completion_record(self.out, work, [table]))
            p.verify_completion(self.out, work)
            table.write_text('modified')
            with self.assertRaisesRegex(ValueError, 'modified'):
                p.verify_completion(self.out, work)
            table.write_text('chrom\tsites\nchr1\t200\n')
            p.atomic_json(work / 'run.json', {**record, 'changed': True})
            with self.assertRaisesRegex(ValueError, 'cache is modified'):
                p.verify_completion(self.out, work)

    def test_chromosome_tsv_preserves_all_rows_values_and_natural_order(self):
        self.out.mkdir()
        rows = [dict(chrom=f'chr{i}', sites=300, best_model='M3', best_hypothesis='3x',
                     delta_bic='12.50000000', bic_2x='40.00000000', bic_3x='27.50000000',
                     bic_4x='NA', status='UNRESOLVED') for i in reversed(range(1, 31))]
        record = {'result': {'sample': 'a', 'status': 'CALLED'}, 'stages': [{'chromosomes': rows}]}
        path = r.write_chromosome_table(self.out, record)
        with path.open() as handle:
            table = csv.DictReader(handle, delimiter='\t')
            self.assertEqual(table.fieldnames, list(r.CHROMOSOME_FIELDS))
            actual = list(table)
        self.assertEqual([row['chrom'] for row in actual], [f'chr{i}' for i in range(1, 31)])
        self.assertEqual(actual[0], {**{k: str(v) for k, v in rows[-1].items()}, 'sample': 'a'})
        record['result']['status'] = 'FAILED'
        r.write_chromosome_table(self.out, record)
        self.assertEqual(len(path.read_text().splitlines()), 1)

    def test_no_fit_report_has_diagnostic_links_and_no_empty_figures(self):
        self.out.mkdir()
        record = {'version': '0.10.5', 'state': 'COMPLETE',
                  'result': p.compact_row('empty', p.empty_evidence('NO_COVERAGE'), {'bases': 0}),
                  'stages': [{'evidence': p.empty_evidence('NO_COVERAGE')}]}
        r.write_chromosome_table(self.out, record)
        files = r.write_sample_report(self.out, record)
        html = (self.out / 'report.html').read_text()
        self.assertEqual(files, [self.out / 'report.html'])
        self.assertIn('NO_COVERAGE', html)
        self.assertIn('href="run.log"', html)
        self.assertIn('href="chromosome_support.tsv"', html)
        self.assertNotIn('details/', html)
        self.assertNotIn('<svg', html)


if __name__ == '__main__':
    unittest.main()
