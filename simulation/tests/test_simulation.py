"""Numerical and reproducibility tests using independently authored fixtures."""
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from simulation.acquisition import acquire
from simulation.basis import analytical_basis
from simulation.config import Artifact, Config, Noise
from simulation.fid import Grid, band_projection, inverse, peak, spectrum
from simulation.lcmodel import write_raw
from simulation.metrics import aggregate, errors, native_absolute_sd, offset_errors, spectral_fidelity
from simulation.noise import complex_noise


class SimulatorTests(unittest.TestCase):
    def setUp(self):
        self.cfg = Config(grid=Grid(points=1024),transients=32,seed=431)
        self.basis = analytical_basis(self.cfg.grid)
        self.a = dict.fromkeys(self.basis.names,1.)

    def generate(self, **changes):
        return acquire(self.basis,self.a,replace(self.cfg,**changes))

    def test_noise_free_reconstruction(self):
        data = self.generate()
        for edit in ('OFF','ON'):
            np.testing.assert_allclose(data.mean_fid(edit,32), self.basis.design(edit).sum(axis=0),atol=3e-17)

    def test_round_trip_and_exact_bin(self):
        g=self.cfg.grid
        target=g.ppm[len(g.ppm)//2+9]
        f=peak(g,target,0)
        s=spectrum(f)
        np.testing.assert_allclose(inverse(s),f,atol=1e-14)
        self.assertEqual(g.ppm[np.argmax(abs(s))],target)
        self.assertAlmostEqual(g.ppm[len(g.ppm)//2],g.reference_ppm)

    def test_frequency_constant_linear_jump_and_walk(self):
        a=Artifact(frequency_hz=5.,drift_hz_per_shot=0.3,freq_jump_shot=16,freq_jump_hz=-3)
        result=self.generate(artifact=a)
        known=5.+0.3*np.arange(32)-3*(np.arange(32)>=16)
        np.testing.assert_allclose(result.frequency_hz,known)
        wrapped=np.angle(result.fids[:,1]/result.ideal_edit_fids[np.arange(32)%2,1])/(2*np.pi*self.cfg.grid.dwell_s)
        np.testing.assert_allclose(wrapped,known,atol=1e-12)
        walked=self.generate(artifact=Artifact(walk_step_hz=.4)).frequency_hz
        self.assertEqual(walked[0],0)
        self.assertTrue(np.std(np.diff(walked))>.20)

    def test_phase_offset_and_jump(self):
        result=self.generate(artifact=Artifact(phase_rad=.8,phase_jump_shot=16,phase_jump_rad=5.8))
        measured=np.angle(result.fids[:,0]/result.ideal_edit_fids[np.arange(32)%2,0])
        f,p=offset_errors(result.frequency_hz,0,measured,result.phase_rad)
        np.testing.assert_allclose(f,0)
        np.testing.assert_allclose(p,0,atol=1e-14)
        self.assertAlmostEqual(result.phase_rad[-1],6.6)

    def test_white_and_correlated_complex_noise(self):
        for rho in (0.,.7):
            z=complex_noise(np.random.default_rng(524),(640,512),2.,rho)
            self.assertLess(abs(z.mean()),.03)
            self.assertAlmostEqual(np.mean(abs(z)**2)/4.,1.,delta=.025)
            self.assertAlmostEqual(np.var(z.real)/2.,1.,delta=.025)
            self.assertAlmostEqual(np.mean(z[:,1:]*z[:,:-1].conj()).real/4,rho,delta=.025)

    def test_seed_repeatability_and_independence(self):
        n=Noise(0.001)
        a,b,c=self.generate(noise=n),self.generate(noise=n),self.generate(noise=n,seed=432)
        np.testing.assert_array_equal(a.fids,b.fids)
        x=(a.fids[::2]-a.ideal_edit_fids[0]).real.ravel()
        y=(c.fids[::2]-c.ideal_edit_fids[0]).real.ravel()
        self.assertLess(abs(np.corrcoef(x,y)[0,1]),.035)

    def test_expected_noise_reduction(self):
        z=complex_noise(np.random.default_rng(851),(1800,32),2.)
        gain=np.sqrt(np.mean(abs(z[:,:8].mean(axis=1))**2)/np.mean(abs(z.mean(axis=1))**2))
        self.assertAlmostEqual(gain,2,delta=.12)

    def test_edit_order_balance_and_sign(self):
        a=self.generate()
        self.assertEqual(a.edit_states[:4].tolist(),['OFF','ON','OFF','ON'])
        np.testing.assert_array_equal(a.acquisition_order,np.arange(32))
        np.testing.assert_allclose(a.mean_fid('DIFF',18), a.ideal_edit_fids[1]-a.ideal_edit_fids[0],atol=2e-17)
        with self.assertRaises(ValueError):
            a.mean_fid('DIFF',17)

    def test_periodic_injection(self):
        a=self.generate(artifact=Artifact(periodic_shots=16,periodic_edit='OFF',periodic_amplitude=.01))
        expected=.01*np.cos(2*np.pi*a.acquisition_order/16)*(a.edit_states=='OFF')
        np.testing.assert_allclose(a.periodic_amplitude,expected)
        np.testing.assert_allclose((a.fids-a.ideal_edit_fids[np.arange(32)%2])[:,0],1.55*expected,atol=1e-15)

    def test_gain_sparse_water_and_lipid(self):
        a=self.generate(artifact=Artifact(log_gain_sd=.1))
        self.assertGreater(a.gain.std(),.04)
        np.testing.assert_allclose(a.fids,a.gain[:,None]*a.ideal_edit_fids[np.arange(32)%2])
        b=self.generate(artifact=Artifact(outlier_count=4,outlier_rms=.005))
        injected=np.max(abs(b.fids-b.ideal_edit_fids[np.arange(32)%2]),axis=1)>0
        self.assertEqual(injected.sum(),4)
        self.assertEqual([bool(x) for x in b.artifact_labels],list(injected))
        for artifact,location in ((Artifact(water_amplitude=.01),4.68),(Artifact(lipid_amplitude=.01),1.30)):
            c=self.generate(artifact=artifact)
            found=c.ppm[np.argmax(abs(spectrum(c.fids[0]-c.ideal_edit_fids[0])))]
            self.assertAlmostEqual(found,location,delta=.04)

    def test_mm_and_linewidth_preserve_truth_definition(self):
        g=self.cfg.grid
        np.testing.assert_allclose([band_projection(x,self.basis.design('DIFF')[-2],g) for x in self.basis.design('DIFF')[-2:]],[1,1])
        perfect=self.generate()
        self.assertAlmostEqual(perfect.gaba_model_projection,2.)
        changed=self.generate(artifact=Artifact(mm_amplitude_scale=2,mm_broadening_hz=18,linewidth_extra_hz=1))
        self.assertEqual(changed.coefficients['GABA'],1)
        self.assertEqual(changed.coefficients['MM30'],2)
        self.assertNotAlmostEqual(changed.gaba_model_projection,3.)

    def test_metrics_with_zero_missing_and_circular_phase(self):
        self.assertEqual(errors(2,0),dict(signed_error=2.,absolute_error=2.,relative_error=None))
        self.assertIsNone(errors(None,4)['signed_error'])
        self.assertEqual(aggregate([1,None,2,3],1)['variance'],1)
        self.assertEqual(aggregate([1,2,3],1)['bias'],1)
        self.assertAlmostEqual(aggregate([1,2,3],1)['rmse'],np.sqrt(5/3))
        self.assertEqual(spectral_fidelity(np.ones(3),np.ones(3)),0.)
        self.assertAlmostEqual(native_absolute_sd(.2,20),.04)
        self.assertIsNone(native_absolute_sd(0,999))

    def test_input_immutability_and_configuration_hash(self):
        original=self.basis.fid.copy()
        a=self.generate(artifact=Artifact(mm_amplitude_scale=.5))
        np.testing.assert_array_equal(original,self.basis.fid)
        self.assertEqual(self.a['MM30'],1)
        with self.assertRaises(ValueError):
            a.fids[0,0]=0
        self.assertEqual(self.cfg.sha256,replace(self.cfg).sha256)
        self.assertNotEqual(self.cfg.sha256,replace(self.cfg,seed=1).sha256)

    def test_output_isolation(self):
        with TemporaryDirectory() as folder:
            actual=Path(folder)/'sample.RAW'
            write_raw(actual,self.basis.fid[0,0],self.cfg.grid)
            original=actual.read_bytes()
            with self.assertRaises(FileExistsError):
                write_raw(actual,2*self.basis.fid[0,0],self.cfg.grid)
            self.assertEqual(actual.read_bytes(),original)
