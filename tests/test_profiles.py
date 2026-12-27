from __future__ import annotations
import sys,unittest,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from profiles import parse,loops,grid,fields
from crystal import metadata,volume
def cif(body):return parse(PathProxy(body))
class PathProxy:
    def __init__(self,s):self.s=s
    def read_bytes(self):return self.s.encode('ascii')
class ProfileTests(unittest.TestCase):
    def test_explicit_two_theta_loop_preserves_source_numbers(self):
        d=cif("""data_x
loop_
_pd_meas_2theta_scan
_pd_meas_counts_total
4.000 9.20
4.025 12.30
4.050 4.80
""")
        r,m,x,z=next(loops(d,'cif'))
        self.assertEqual((r['axis_type'],r['axis_method']),('2theta','explicit'))
        self.assertEqual(x[0],[('4.000','9.20'),('4.025','12.30'),('4.050','4.80')])
    def test_separate_same_length_coordinate_loop(self):
        d=cif("""data_x
loop_
_pd_meas_2theta_scan
4.0
4.5
5.0
loop_
_pd_meas_intensity_total
8
10
8
""")
        r,m,x,z=next(loops(d,'cif'))
        self.assertFalse(z)
        self.assertEqual(r['axis_method'],'separate loop coordinates')
        self.assertEqual(x[0], [('4.0','8'),('4.5','10'),('5.0','8')])
    def test_declared_axis_grid_checks_point_count_and_keeps_exact_step(self):
        d=cif("""data_x
_pd_meas_2theta_range_min 4.00
_pd_meas_2theta_range_inc 0.025
_pd_meas_2theta_range_max 4.05
loop_
_pd_meas_counts_total
5
9
2
""")
        r,m,x,z=next(loops(d,'cif'))
        self.assertEqual(r['axis_method'],'range')
        self.assertEqual(x[0],[('4.000','5'),('4.025','9'),('4.050','2')])
    def test_rejects_calculated_only_profile(self):
        d=cif("""data_x
_pd_calc_2theta_corrected 4
_pd_calc_intensity_total 5
""")
        self.assertEqual(list(loops(d,'cif')),[])
    def test_rejects_powder_reflection_index_list(self):
        d=cif("""data_x
loop_
_refln_index_h
_refln_index_k
_pd_meas_intensity_total
1 2 10
2 3 14
""")
        rows=list(loops(d,'cif'))
        self.assertEqual(rows[0][3],'reflection indices only')
    def test_hkl_intensity_must_have_axis_in_same_source_file(self):
        hkl=cif("""data_x
_cod_database_code 1234567
_cod_data_source_block sample
loop_
_pd_meas_counts_total
4
7
""")
        linked_cif=cif("""data_x
_cod_database_code 1234567
_cod_database_fobs_code 1234567
_cod_data_source_block sample
_pd_meas_2theta_range_min 4.0
_pd_meas_2theta_range_inc 0.5
_pd_meas_2theta_range_max 4.5
""")
        rec,metadata,data,reason=next(loops(hkl,'hkl',linked_cif))
        self.assertIsNone(data)
        self.assertEqual(rec['role'],'hkl')
        self.assertEqual(reason,'coordinate available only in linked file; cross-file intensity-axis pairing prohibited')
    def test_wrong_range_count_is_recorded_as_excluded(self):
        d=cif("""data_x
_pd_meas_2theta_range_min 5
_pd_meas_2theta_range_inc 0.1
_pd_meas_2theta_range_max 10
loop_
_pd_meas_counts_total
5
9
2
""")
        r,m,x,z=next(loops(d,'cif'))
        self.assertIsNone(x)
        self.assertEqual(z,'range and point count disagree')
    def test_volume_is_independently_recomputed(self):
        result=volume(dict(a='4',b='5',c='6',alpha='90',beta='90',gamma='90',cell_volume='120'))
        self.assertEqual(result['cell_volume_recomputed'],'120.0000000000')
        self.assertEqual(result['cell_volume_difference'],'0.0000000000')
    def test_cell_uncertainty_is_preserved(self):
        d=cif("""data_x
_chemical_formula_sum 'Si O2'
_journal_name_full 'Test journal'
_journal_paper_doi 10.1/example
_cell_length_a 5.4321(3)
_cell_length_b 5.43
_cell_length_c 5.44
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 120
_cell_volume 138.876(2)
_symmetry_cell_setting trigonal
""")[0]
        row=metadata(fields(d),fields(d),dict(axis_type='2theta',axis_tag='_pd_meas_2theta_scan'),fields(d))
        self.assertEqual(row['a'],'5.4321')
        self.assertEqual(row['value_uncertainty']['a'],'0.0003')
        self.assertEqual(row['value_uncertainty']['cell_volume'],'0.002')
        self.assertEqual(row['source'],'COD')
        self.assertEqual(row['journal'],'Test journal')
        self.assertEqual(row['doi'],'10.1/example')
if __name__=='__main__':unittest.main()

