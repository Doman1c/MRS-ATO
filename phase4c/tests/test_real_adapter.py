"""Test real-data metadata and conventions using an analytical array fixture."""
import unittest

import numpy as np

from phase4c.adapter import from_native
from simulation.fid import Grid, peak, spectrum


def fixture():
    hz=123.2525
    g=Grid(reference_ppm=4.7+.5/(4096*.00025*hz),hz_per_ppm=hz)
    off=peak(g,3.02,8)
    on=off-.06*peak(g,2.01,10)
    values=np.repeat(np.stack([on,off],axis=-1)[:,None,:],16,axis=1)
    payload={"fids":values,"spectra_probe":spectrum(values[:,[0,-1],:].transpose(1,2,0)).transpose(2,0,1),
             "time":g.time,"ppm":g.ppm,"dwell_s":g.dwell_s,"tx_hz":(hz+.05)*1e6,"fida_hz_per_ppm":hz,
             "center_ppm":4.7,"water_fids":peak(g,4.68,7)[:,None]}
    selection={"selected_acquired_transients":32,"offset_records":160,"original_scan_counter":np.arange(161,193),
               "original_set_zero_based":np.repeat(np.arange(80,96),2),"original_eco_zero_based":np.tile([0,1],16)}
    metadata={"status":"unregistered_coil_combined","registration":False,"averaging":False}
    return payload,selection,metadata


class RealAdapterTests(unittest.TestCase):
    def test_native_edit_order_indices_complex_fids_and_units(self):
        payload,selection,metadata=fixture()
        scan=from_native(payload,selection,metadata)
        np.testing.assert_array_equal(scan.acquisition_index,selection["original_scan_counter"])
        np.testing.assert_array_equal(scan.observed.pair_index,selection["original_set_zero_based"])
        self.assertEqual(scan.observed.edit[:2].tolist(),[1,0])
        np.testing.assert_array_equal(scan.observed.fids[1],payload["fids"][:,0,1])
        self.assertFalse(scan.observed.fids.flags.writeable)
        self.assertEqual(scan.audit["amplitude_scale"],1.)
        self.assertAlmostEqual(scan.audit["tx_minus_fida_hz_per_ppm"],.05)

    def test_reject_averaged_and_conjugated_signals(self):
        payload,selection,metadata=fixture()
        with self.assertRaisesRegex(ValueError,"before registration or averaging"):
            from_native(payload,selection,metadata|{"registration":True})
        with self.assertRaisesRegex(ValueError,"conjugation"):
            from_native(payload|{"fids":payload["fids"].conj()},selection,metadata)

    def test_reject_rebased_original_indices_and_mismatched_ppm(self):
        payload,selection,metadata=fixture()
        with self.assertRaisesRegex(ValueError,"pair layout"):
            from_native(payload,selection|{"original_set_zero_based":np.repeat(np.arange(16),2)},metadata)
        with self.assertRaisesRegex(ValueError,"ppm labels"):
            from_native(payload|{"ppm":payload["ppm"]+.01},selection,metadata)

    def test_reject_missing_or_degenerate_water(self):
        payload,selection,metadata=fixture()
        with self.assertRaisesRegex(ValueError,"subject-matched"):
            from_native(payload|{"water_fids":payload["water_fids"]*0},selection,metadata)


if __name__=="__main__":
    unittest.main()
