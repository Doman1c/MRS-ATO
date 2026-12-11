# Technical notes

[English](TECHNICAL_NOTES.md) | [简体中文](TECHNICAL_NOTES.zh-CN.md) | [Home](../README.md)

## Acquisition-length study (Phases 0–2)

The course pilot started with a Siemens Big GABA MEGA-PRESS recording (TE 68 ms, TR 2 s) and an independently acquired water reference. The local workflow checked TWIX headers and ADC integrity, copied selected transients without altering the input, and ran each window in a separate Osprey preprocessing job. Full-acquisition replay checked numerical reproducibility. Separate payload and edit-balance checks verified reduced-NA slicing, with spectrum checks covering chemical-shift reference, difference direction and shifted-window stability.

The main acquisition-length study used native Osprey RobSpecReg (B0) and frozen LCModel fitting. OFF provided tCr and tNAA. DIFF provided the model-defined GABA+MM30 and edited Glx. One fixed water calibration was used within each compatible acquisition. Physical RF/receiver phase cycling remains **UNVERIFIED**. A 32-transient candidate block covers complete cycles only if the joint period divides 32 and advances continuously.

Phase 2 kept the prespecified development and held-out groups separate. Local checks distinguished availability, protocol compatibility, conditional pass and fit eligibility. Fixed-window results remained in the descriptive record when a window-sensitivity gate failed. The primary endpoint used the technically eligible group. The subject was the statistical unit, with overlapping prefixes and shifted windows used for within-scan sensitivity.

| Question | Measurement |
| --- | --- |
| How does SNR scale? | Subject-level log-space slopes for OFF and DIFF and a square-root reference |
| How consistent is GABA+? | Signed and absolute deviations from the same subject's full fit |
| How stable are the fits? | Native relative %SD, residual, linewidth, failure and QC states |
| Does window position matter? | Paired half-window changes and frequency, phase and weighting diagnostics |

LCModel's reported relative %SD is a rounded model-based uncertainty estimate. Repeat-scan variability and accuracy require separate evidence. Full acquisitions have their own fitting uncertainty. The native amplitude scale supports within-subject comparisons. Nominal metabolite acquisition time is NA × TR and excludes preparation and calibration overhead.

## Simulation and method freeze (Phases 3–4A)

The simulator separates known generator coefficients, fitted complex waveform projection and native LCModel outcomes. The physical-basis benchmark combined separately obtained Siemens TE68 basis waveforms with analytical MM30. The tested fixed calibration failed to generalize across stress conditions. The public demo uses analytical fixtures.

The shared registration uses 3.88–4.15 ppm and preserves original ON/OFF pair IDs. B3-new averages equally, A1 uses shared-pair MSE-inspired weights and A3 uses shared-pair Huber-inspired weights. A3 is the frozen candidate. A4 and PCARA are the historical periodic-constraint and ESS-guard ablations, respectively. Native Osprey was marked `B0_SYNTHETIC_LIMITED` for the independent synthetic comparison. [Algorithm design](PCARA_ALGORITHM_DESIGN.md)

## Independent simulation (Phase 4B)

The workflow used 160 development realizations and 800 independent realizations. Five methods evaluated at four NA levels produced 16,000 independent-benchmark method–window combinations. The primary metric was projection NRMSE against the clean complex target. Bootstrap draws resampled whole realizations within a scenario and preserved method and NA pairing. [Statistical protocol](PHASE4B_STATISTICAL_PROTOCOL.md)

Across the four NA levels, A3 reduced projection NRMSE by **9.1–18.6%** against B3-new in sparse corruption. A3 showed no consistent advantage over A1. A4 and PCARA yielded no consistent incremental benefit.

## Retrospective real-data evaluation (Phase 4C)

The local adapter exported coil-combined Siemens TWIX FIDs before transient registration, preserving original pair IDs and matched water. B3-new, A1 and A3 shared registration, postprocessing, and subject-specific LCModel basis, CONTROL and fixedGauss settings. Native Osprey served as the full-pipeline reference.

The adapter supported five acquisitions and 35 retrospective windows. At NA 256, A1 was closer to its own full-window GABA+MM30 fit than A3 was to its own in four of five acquisitions. The evaluation could establish workflow transfer and describe internal fit consistency. It provided no evidence of superiority over native Osprey, improved clinical accuracy or a uniform reduction in scan time.

## Reproducibility and release scope

The source package contains the portable tests and the 40-record analytical smoke. Full historical reproduction needs local approved Siemens acquisitions and matched water, MATLAB R2025b, Osprey 2.9.6 development commit `f8ab1e33d9daca3043c66d243a6f670f2478dd9a`, the required FID-A routines, LCModel 6.3-1R and separately obtained basis and CONTROL files. Local runs retain hashes, indices, runtime, versions and failure states in isolated run directories. [Reproduction commands](REPRODUCIBILITY.md) · [Dependency and source notices](DEPENDENCIES.md)

## Further reading

- [Big GABA](https://doi.org/10.1016/j.neuroimage.2017.07.021)
- [Osprey methods](https://doi.org/10.1016/j.jneumeth.2020.108827)
- [Robust spectral registration](https://doi.org/10.1002/nbm.4368)
- [LCModel](https://doi.org/10.1002/nbm.698)
- [Limitations of relative CRLB filtering](https://doi.org/10.1002/mrm.25568)
- [Temporal subsampling (2025)](https://doi.org/10.1002/nbm.70097)
- [Quality-aware transient weighting (2026)](https://doi.org/10.1002/mrm.70398)
