"""Checks for evidence-based manifest fields."""
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from material_evidence import assess
from phase_evidence import temperature, phase_references, mass_ranking


class MeasurementTemperature(unittest.TestCase):
    def test_scan_takes_priority_and_keeps_uncertainty(self):
        scan = {'_diffrn_measurement_temperature': ['98.50(12)']}
        model = {'_diffrn_ambient_temperature': ['300']}
        self.assertEqual(temperature(scan, model), (
            '98.50', '0.12', '98.50(12)', 'profile', '_diffrn_measurement_temperature'))

    def test_reported_ambient_in_linked_cif(self):
        self.assertEqual(temperature({}, {'_diffrn_ambient_temperature': ['9']})[:4],
                         ('9', '', '9', 'structure'))

    def test_no_cell_synthesis_or_zero_as_measurement_temperature(self):
        other = {'_cell_measurement_temperature': ['305'], '_pd_prep_temperature': ['1050']}
        self.assertEqual(temperature(other, other)[0], '')
        scan = {'_diffrn_ambient_temperature': ['0']}
        self.assertEqual(temperature(scan, {'_diffrn_ambient_temperature': ['300']})[:3],
                         ('', '', '0'))


class PhaseIdentification(unittest.TestCase):
    def test_distinct_phase_codes_in_reflection_loop(self):
        block = gemmi.cif.read_string("""data_test
loop_
_refln_index_h
_refln_index_k
_refln_index_l
_pd_refln_phase_id
1 2 3 X
2 3 4 X
3 4 5 Y
""").sole_block()
        self.assertEqual(phase_references(block), ('_pd_refln_phase_id', ['X', 'Y']))

    def test_incomplete_ids_and_unindexed_tables_are_excluded(self):
        for text in [
            'loop_\n_refln_phase_id\n_refln_index_h\n_refln_index_k\n_refln_index_l\n1 2 3 4\n? 2 3 3',
            'loop_\n_refln_phase_id\n_other\n1 3\n2 4',
        ]:
            self.assertEqual(phase_references(gemmi.cif.read_string(
                'data_test\n' + text + '\n').sole_block()), ('', []))

    def rank(self, fractions, model='B', n='2'):
        scan = {'_pd_block_id': ['s'], '_pd_phase_block_id': ['A', 'B'][:len(fractions)],
                '_pd_phase_id': ['1', '2'][:len(fractions)], '_pd_phase_mass_%': fractions}
        return mass_ranking({'_pd_block_id': [model]}, scan, n, {})

    def test_match_structure_by_id_not_row_order(self):
        self.assertEqual(self.rank(['51.3(5)', '48.69'])['phase_class'], 'minor phase')
        self.assertEqual(self.rank(['42.4(6)', '57.58'])['phase_class'], 'major phase')
        self.assertEqual(self.rank(['20', '80'], 'X')['phase_class'], '')
        self.assertEqual(self.rank(['20', '80'], 'b')['phase_class'], '')

    def test_reject_unresolved_masses_and_incomplete_list(self):
        for fractions in (['50', '50'], ['90(160)', '10(160)'], ['5', '20'], ['10', '?'],
                          ['0', '100'], ['75']):
            self.assertEqual(self.rank(fractions, 'A')['phase_class'], '')

    def test_one_phase_requires_full_reported_mass(self):
        self.assertEqual(self.rank(['100'], 'A', '1')['phase_class'], 'major phase')
        self.assertEqual(self.rank(['99.9'], 'A', '1')['phase_class'], '')

    def test_linked_mass_table_requires_matching_scan_and_phase_ids(self):
        model = {'_pd_block_id': ['p'], '_pd_block_diffractogram_id': ['s'],
                 '_pd_phase_block_id': ['P', 'Q'], '_pd_phase_id': ['2', '3'],
                 '_pd_phase_mass_%': ['18', '82']}
        for scan, ids, expected in [('s', ['3', '2'], 'minor phase'),
                                    ('t', ['3', '2'], ''), ('s', ['1', '2'], '')]:
            self.assertEqual(mass_ranking(model, {'_pd_block_id': [scan]}, '2',
                                         {'_pd_refln_phase_id': ids})['phase_class'], expected)


class Chemistry(unittest.TestCase):
    def classify(self, formula, name, mineral='?'):
        with TemporaryDirectory() as folder:
            path = Path(folder) / 'test.cif'
            path.write_text(f"data_test\n_chemical_name_common '{name}'\n"
                            f"_chemical_name_mineral '{mineral}'\n", encoding='utf8')
            return assess(str(path), 'test', formula)[0]

    def test_mineral_requires_corroboration(self):
        self.assertEqual(self.classify('Ag2 S', 'Argentite', 'Argentite'), 'mineral')
        self.assertEqual(self.classify('Ag2 S', 'silver sulfide', '??'), 'inorganic')

    def test_composition_and_ambiguous_mixtures(self):
        self.assertEqual(self.classify('C2 H6 O', 'ethanol'), 'organic')
        self.assertEqual(self.classify('C4 H4 O4 Zn', 'zinc metal-organic framework'), 'metal-organic')
        self.assertEqual(self.classify('C2 H3 Na O2', 'salt'), '')
        self.assertEqual(self.classify('Al C6 H8 Na O20 Si4', 'zeolite with guests'), '')


if __name__ == '__main__':
    unittest.main()

