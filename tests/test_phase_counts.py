"""Regression tests for the CBD sample-level phase rules."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from phase_counts import determine
from manifest_rows import json_row


class PhaseCountTests(unittest.TestCase):
    def decide(self, scan, model=None, refs=('', []), publication=None):
        key = ('42', 'powder', 'COD_42.hkl', '10.10/example')
        records = {key: publication} if publication else {}
        with patch('phase_counts.publication_records', return_value=records):
            return determine(model or {}, scan, refs, *key)

    def test_single_phase_name(self):
        entry = self.decide({}, {'_pd_phase_name': ['alpha', 'Alpha', 'alpha']})
        self.assertEqual((entry['phase_count'],entry['phase_class'],entry['phase_source']),(1,'single','cif'))

    def test_multiple_names_and_repeated_phase(self):
        r = self.decide({'_pd_phase_name':['Calcite', 'Quartz', 'Quartz']})
        self.assertEqual((r['phase_count'],r['phase_class']),(2,'multi'))

    def test_scan_ids_override_model_name_and_paper(self):
        r = self.decide({'_pd_phase_id':['4','8','4']},{'_pd_phase_name':['quartz']},
                        publication={'phase_count':'1'})
        self.assertEqual((r['phase_count'],r['phase_class'],r['phase_source']),(2,'multi','cif'))

    def test_distinct_blocks_do_not_sum_with_names(self):
        r = self.decide({'_pd_phase_block_id':['one','two'], '_pd_phase_name':['a','b']})
        self.assertEqual(r['phase_count'],2)

    def test_missing_values_do_not_imply_single(self):
        for s in ({'_chemical_formula_sum':['Na Cl']},{'_pd_phase_mass_%':['100']},
                  {'_pd_phase_id':['1','?']},{'_pd_phase_name':['300K']},
                  {'_pd_phase_name':['from C:/test/lab.cif']},{'_pd_phase_name':['.']},{}):
            r = self.decide(s)
            self.assertEqual((r['phase_count'],r['phase_class'],r['phase_source']),('','','not_reported'))

    def test_publication_can_resolve_an_empty_tag(self):
        r = self.decide({'_pd_phase_name':['?']},publication={'phase_count':'3','location':'Abstract',
                        'reference':'https://doi.org/10.10/example','evidence':'Target and two impurities.'})
        self.assertEqual((r['phase_count'],r['phase_class'],r['phase_source']),(3,'multi','publication'))

    def test_incomplete_model_and_reflection_only(self):
        for model in ({},{'_pd_phase_id':['1']}):
            r = self.decide({},model,('_pd_refln_phase_id',['1','2']))
            self.assertEqual((r['phase_count'],r['phase_class'],r['phase_source']),('','','not_reported'))
            self.assertEqual(r['reflection_ids'],'1 | 2')

    def test_json_integer_and_missing_string(self):
        r={'sample_id':'CBD_000001','phase_class':'multi','phase_count':'2','phase_source':'cif','a':'2.000'}
        self.assertEqual(json_row(r),dict(r,phase_count=2))
        r.update(phase_count='',phase_class='',phase_source='not_reported')
        self.assertEqual(json_row(r),r)
        with self.assertRaises(ValueError):
            json_row(dict(r,phase_class='single'))


if __name__ == '__main__':
    unittest.main()

