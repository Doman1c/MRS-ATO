"""Tests for the Phase 3B estimands, edited acquisition and data-only boundary."""
import unittest

import numpy as np

from simulation.basis import analytical_basis
from simulation.benchmark_metrics import errors, osprey_ppm, peak_snr, registration_rmse, sample_errors
from simulation.benchmark_preprocess import AlignedTransients, WeightSpec, cancellation, correction, diagnostic_weights
from simulation.benchmark_preprocess import estimate_registration, weighted_average
from simulation.calibration_3b import design
from simulation.fid import Grid, band_projection, peak
from simulation.realism import Observation, covariance_noise, generate, periodic_trace, surrogate_mm
from simulation.waveform_fit import WaveformFit


class BenchmarkTests(unittest.TestCase):
    def setUp(self):
        self.grid=Grid(points=1024)
        self.basis=analytical_basis(self.grid)
        self.ranges=dict.fromkeys(self.basis.names,(.9,1.1))

    def generate(self,case=None,seed=86110):
        return generate(self.basis,self.ranges,case or {},seed,32)

    def test_repeat_and_independence(self):
        a,t=self.generate({"sigma":.0004})
        b,_=self.generate({"sigma":.0004})
        c,u=self.generate({"sigma":.0004},seed=86111)
        np.testing.assert_array_equal(a.fids,b.fids)
        self.assertGreater(np.linalg.norm(a.fids-c.fids),.1)
        self.assertNotEqual(dict(t.coefficients),dict(u.coefficients))
        self.assertFalse(hasattr(a,"noise"))
        self.assertFalse(a.fids.flags.writeable)

    def test_independent_correlation_axes(self):
        z=covariance_noise(np.random.default_rng(789),(500,420),.4,.63,.31)
        var=np.mean(abs(z)**2)
        self.assertAlmostEqual(var,.16,delta=.004)
        self.assertAlmostEqual((z[1:]*z[:-1].conj()).real.mean()/var,.31,delta=.025)
        self.assertAlmostEqual((z[:,1:]*z[:,:-1].conj()).real.mean()/var,.63,delta=.025)

    def test_data_only_registration_on_known_shots(self):
        ref=peak(self.grid,3.02,5.)
        off=np.arange(12)-5
        phi=np.linspace(-.5,.5,12)
        data=ref*np.exp(1j*(2*np.pi*off[:,None]*self.grid.time+phi[:,None]))
        obs=Observation(data,np.arange(12)%2,np.arange(12)//2,self.grid)
        actual_hz,actual_phi=estimate_registration(obs)
        ferr,perr=registration_rmse(actual_hz,actual_phi,off,phi,obs.edit)
        self.assertLess(ferr,.06)
        self.assertLess(perr,.02)
        self.assertFalse(np.all(actual_hz==off))

    def test_oracle_and_editing_efficiency(self):
        obs,t=self.generate({"smooth_hz":4,"phase_sd":.2,"editing_sd":.2})
        corrected=correction(obs,t.frequency_hz,t.phase_rad)
        np.testing.assert_allclose(corrected.fids,t.clean_fids,atol=1e-15)
        self.assertGreater(np.std(t.efficiency[1::2]),.03)
        np.testing.assert_equal(t.efficiency[::2],1.)
        self.assertEqual(np.count_nonzero(t.outliers),0)

    def test_fixed_template_is_not_fitted_waveform(self):
        b=self.basis
        g=self.grid
        delta=b.design("DIFF")
        coef=np.array([1,.5,3,1,1,1,1.5,.4])
        true=(coef[:,None]*delta*np.exp(-np.pi*7*g.time+2j*np.pi*5*g.time+1j*.27)).sum(axis=0)
        fit=WaveformFit(b).fit(true)
        self.assertAlmostEqual(fit.freq_hz,5.)
        self.assertAlmostEqual(fit.phase_rad,.27)
        self.assertAlmostEqual(fit.linewidth_hz,7.)
        target=(coef[-2:,None]*delta[-2:]*np.exp(-np.pi*7*g.time+2j*np.pi*5*g.time+1j*.27)).sum(axis=0)
        self.assertAlmostEqual(fit.projection,band_projection(target,delta[-2],g),places=10)
        self.assertAlmostEqual(fit.approx_projection,1.9,places=10)
        self.assertGreater(abs(fit.approx_projection-fit.projection),.05)

    def test_mm_surrogates_and_basis_truth(self):
        b=self.basis
        a=surrogate_mm(b,"asymmetric")
        m=surrogate_mm(b,"multiband")
        self.assertGreater(np.linalg.norm(a-m),.0001)
        self.assertAlmostEqual(band_projection(a,b.design("DIFF")[-2],self.grid),1.)
        self.assertAlmostEqual(band_projection(m,b.design("DIFF")[-2],self.grid),1.)

    def test_peak_snr_native_windows_and_ties(self):
        for edit in ("OFF","DIFF"):
            pp=osprey_ppm(self.grid)
            noise_mask=(pp>-2)&(pp<0)
            oscillation=np.sin(np.arange(noise_mask.sum())*.8)
            z=np.zeros(len(pp),dtype=complex)
            z[noise_mask]=3+.2*pp[noise_mask]+.4j+oscillation
            idx=np.argmin(abs(pp-3.01))
            z[idx]=9+12j
            manually=(15-z[noise_mask].real.mean())/np.std(oscillation-np.polyval(np.polyfit(pp[noise_mask],oscillation,2),pp[noise_mask]),ddof=1)
            self.assertAlmostEqual(peak_snr(z,pp,edit),manually)
            z[idx+1]=z[idx]
            self.assertEqual(peak_snr(z,pp,edit),0)

    def test_periodic_cancellation_offset_gap_and_weights(self):
        edit=np.arange(64)%2
        pair=np.arange(64)//2
        unit=np.ones(64)
        for offset in (0,3,8):
            val=periodic_trace(64,16,1,offset)
            exact=cancellation(val,edit,pair,unit,8)
            self.assertAlmostEqual(exact["diff_residual"],0.)
            self.assertEqual(exact["complete_pairs"],32)
            lost=unit.copy(); lost[8]=0
            asym=cancellation(val,edit,pair,lost,8)
            self.assertGreater(abs(asym["diff_residual"]),1e-5)
            self.assertEqual(asym["incomplete_pairs"],1)
            lost[9]=0
            missing_pair=cancellation(val,edit,pair,lost,8)
            self.assertEqual(missing_pair["incomplete_pairs"],0)
            self.assertEqual(missing_pair["absent_pairs"],1)
        block=cancellation(periodic_trace(64,16,1,offset=0,drift=.5),edit,pair,unit,8)
        self.assertGreater(abs(block["diff_residual"]),1e-6)

    def test_weights_and_effective_ns(self):
        obs,_=self.generate({"outliers":6,"outlier_rms":.012})
        data=AlignedTransients(obs,{},{"basis":"synthetic"})
        out=weighted_average(data,WeightSpec(np.ones(16),"pair",{}))
        self.assertEqual(out["kish_off"],16)
        self.assertEqual(out["kish_on"],16)
        unequal=weighted_average(data,diagnostic_weights(data,True))
        self.assertLessEqual(unequal["kish_off"],16)
        self.assertAlmostEqual(unequal["kish_off"],unequal["kish_on"])
        np.testing.assert_allclose(unequal["diff"],unequal["on"]-unequal["off"])
        with self.assertRaises(ValueError):
            weighted_average(data,WeightSpec(np.zeros(16),"pair",{}))

    def test_bias_variance_identity_and_undefined_relative(self):
        result=sample_errors([0,3,5,None],[1,1,3,2])
        self.assertEqual(result["n"],3)
        self.assertAlmostEqual(result["variance_sample"],1.5*result["variance_population"])
        self.assertAlmostEqual(result["identity_error"],0.)
        self.assertIsNone(errors(1.,0.)["relative_error"])
        self.assertIsNone(sample_errors([2.],[0.])["nrmse_rms_truth"])

    def test_calibration_cases_and_seeds_are_disjoint(self):
        all_cases=list(design(83000,84000))
        self.assertEqual(len({s for _,s,_ in all_cases}),17)
        self.assertEqual(len({r[1:] for _,_,r in all_cases}),17)


if __name__=="__main__":
    unittest.main()
