"""Radiation evidence and scan-specific assignment checks."""
from pathlib import Path
import sys
import unittest
import gemmi

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from profiles import fields
from radiation import LAB, SYNCH, UNKNOWN, for_profile, radiation


class RadiationTests(unittest.TestCase):
    def check(self, label, scan, model=None, rec=None, allow_model=True):
        result = radiation(scan, model or {}, rec or {}, allow_model)
        self.assertEqual(result['radiation_source'], label)
        self.assertEqual(result['radiation_source_evidence']=='not_reported',label==UNKNOWN)
        if label!=UNKNOWN:
            self.assertIn(result['radiation_tag'],result['radiation_source_evidence'])
        return result

    def test_never_use_wavelength_target_or_model_name(self):
        for wave in ['1.5406', '1.0', '2.54', '0.45']:
            self.check(UNKNOWN, {'_diffrn_radiation_wavelength':[wave]})
            self.check(UNKNOWN, {'_diffrn_radiation_wavelength':[wave],
                                 '_diffrn_source_target':['Cu'],'_diffrn_radiation_type':['Cu K\\a'],
                                 '_diffrn_measurement_device_type':['Bruker D8']})
        self.check(UNKNOWN, {'_pd_block_id':['2020|exp|author|Synchrotron']})
        self.check(UNKNOWN, {'_diffrn_radiation_type':['X-ray']})
        self.check(UNKNOWN, {})

    def test_lab_sources(self):
        for term in ['sealed tube','rotating-anode X-ray tube','Laboratory',
                     'fine-focus sealed X-ray tube','X-ray tube']:
            self.check(LAB, {'_diffrn_source':[term]})

    def test_synchrotron_sources(self):
        for key,term in [('_pd_instr_location','ID31 beam line'),
                         ('_diffrn_radiation_type','Synchrotron X-rays'),
                         ('_pd_instr_radiation_type','synchrotron'),
                         ('_diffrn_source','Beamline 11-BM, Argonne National Laboratory')]:
            self.check(SYNCH,{key:[term]})
        self.check(SYNCH,{'_diffrn_radiation_probe':['x-ray'],'_diffrn_measurement_device_type':['ALBA-bl04']})

    def test_direct_probes(self):
        for tag in ['_diffrn_radiation_type','_pd_instr_radiation_type','_diffrn_radiation_probe','_pd_instr_radiation_probe']:
            self.check('electron',{tag:['electron']})
            self.check('neutron',{tag:['Neutron']})
            self.check('other',{tag:['gamma-ray']})

    def test_scan_priority_and_beamline_names(self):
        self.check('neutron',{'_pd_instr_radiation_probe':['neutron'],'_diffrn_source_type':['ISIS TS1 beamline HRPD']},
                   {'_diffrn_radiation_probe':['x-ray']})
        self.check(LAB,{'_diffrn_source':['sealed tube'],'_pd_instr_location':['Center for Neutron Research']})
        self.check(UNKNOWN,{'_pd_instr_location':['Argonne National Laboratory']})
        self.check(UNKNOWN,{'_diffrn_radiation_probe':['X-ray']},{'_diffrn_radiation_type':['neutron']})

    def test_time_of_flight(self):
        self.check('neutron',{},rec={'axis_type':'tof','axis_tag':'_pd_meas_time_of_flight'})
        self.check('neutron',{'_pd_meas_scan_method':['TOF']})
        self.check('neutron',{'_diffrn_measurement_device_type':['time of flight powder diffractometer']})

    def test_only_linked_instrument_can_supply_missing_source(self):
        scan={'_pd_block_id':['A'],'_diffrn_radiation_probe':['x-ray']}
        model={'_pd_block_diffractogram_id':['a'], '_diffrn_source':['synchrotron']}
        self.assertEqual(for_profile(scan,model,{},True,False)['radiation_origin'],'structure')
        model['_pd_block_diffractogram_id']=['a','b']
        self.assertEqual(for_profile(scan,model,{},False,False)['radiation_source'],UNKNOWN)
        model['_pd_block_diffractogram_id']=['B']
        self.assertEqual(for_profile(scan,model,{},True,False)['radiation_source'],UNKNOWN)

    def test_loop_tags_and_conflicting_sources(self):
        doc=gemmi.cif.read_string('data_x\nloop_\n_diffrn_radiation_type\n_diffrn_radiation_wavelength\nneutron 1.4\n')
        self.check('neutron',fields(doc.sole_block()))
        self.check(UNKNOWN,{'_diffrn_radiation_type':['neutron','electron']})
        self.check(UNKNOWN,{'_diffrn_source':['sealed tube','synchrotron']})


if __name__=='__main__':
    unittest.main()

