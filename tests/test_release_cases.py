import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from profiles import fields,grid,loops,splitnum
from crystal import metadata
from test_profiles import cif

class ReleaseCases(unittest.TestCase):
    def test_direct_time_preferred_over_secondary_d_spacing(self):
        d=cif("""data_s
loop_
_pd_meas_time_of_flight
_pd_proc_d_spacing
_pd_proc_intensity_net
31.0 0.1 10(4)
32.0 0.2 12(5)
""")
        rec,_,data,reason=next(loops(d,'cif'))
        self.assertEqual(rec['axis_type'],'tof')
        self.assertEqual(data[0],[('31.0','10'),('32.0','12')])
        self.assertEqual(data[1][1],(2,'','5'))
    def test_missing_values_stay_out_of_xy(self):
        d=cif("""data_s
loop_
_pd_meas_2theta_scan
_pd_meas_counts_total
1 10
? 15
3 .
4 -1
""")
        rec,_,data,reason=next(loops(d,'cif'))
        self.assertEqual(rec['omitted_row_numbers'],[2,3])
        self.assertEqual(data[0],[('1','10'),('4','-1')])
    def test_missing_increment_is_never_inferred(self):
        m={'_pd_meas_2theta_range_min':['1'],'_pd_meas_2theta_range_max':['10']}
        self.assertEqual(grid(m,12,'meas')[0],[])
    def test_declared_count_permits_accumulated_print_rounding(self):
        m={'_pd_meas_2theta_range_min':['20.0'],'_pd_meas_2theta_range_max':['80.023'],'_pd_meas_2theta_range_inc':['0.0499']}
        self.assertEqual(grid(m,1205,'meas')[0],[])
        m['_pd_meas_number_of_points']=['1205']
        x,_,_,report=grid(m,1205,'meas')
        self.assertEqual(len(x),1205)
        self.assertEqual(x[-1],'80.0796')
        self.assertIn('rounding',report['tolerance_basis'])
        self.assertEqual(grid(m,1208,'meas')[0],[])
    def test_tof_instrument_with_d_spacing_has_no_single_wavelength(self):
        m={'_diffrn_measurement_device_type':['time of flight powder diffractometer'],'_diffrn_radiation_wavelength':['-1']}
        r=metadata(m,m,{'axis_type':'d','axis_tag':'_pd_proc_d_spacing'},m)
        self.assertEqual(r['measurement_mode'],'tof')
        self.assertEqual(r['wavelength'],'')
        self.assertEqual(r['reported_numeric_tokens']['wavelength_reported'],['-1'])
    def test_cif_mount_geometry_and_explicit_doi_url(self):
        m={'_pd_spec_mount_mode':['transmission'],'_journal_article_reference':['https://doi.org/10.1234/test'],'_diffrn_measurement_device_type':['Debye Scherrer']}
        r=metadata(m,m,{'axis_type':'2theta'},m)
        self.assertEqual(r['measurement_mode'],'transmission')
        self.assertEqual(r['diffraction_geometry'],'Debye-Scherrer')
        self.assertEqual(r['doi'],'10.1234/test')
        self.assertFalse(r['phase_count'])
        self.assertFalse(r['phase_class'])
        self.assertFalse(r['material_class'])
    def test_exponent_su(self):
        self.assertEqual(splitnum('4.35(6)E-2'),('4.35E-2','0.0006'))
if __name__=='__main__':unittest.main()
