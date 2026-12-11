# Phase 4A shared-pair averaging

Each selected FID window carries its edit states and original pair IDs. The processor uses complete, finite OFF/ON pairs in ascending original ID. A missing or nonfinite half removes its entire pair and records the original ID. A duplicate edit state or a window with no valid pair is an error. The equal-weight reference uses the same retained support as every weighted method.

## Common reference

B3-new estimates relative shifts and phase within each edit state from observed complex FIDs. Two passes use the Cartesian complex median as the state template over the first 384 points. Fractional FFT-peak interpolation estimates frequency and a complex inner product estimates phase. Corrections are centered on the state's median gauge before matching the two state medians in the tapered 3.88–4.15 ppm band. The relative result is split symmetrically across the states. The 0.04 Hz and 0.015 rad deadbands accommodate the small genuine edit difference measured in the candidate-band audit. The estimated thresholds and coherence are logged for every window. The group retains the observed common gauge. DIFF is weighted ON minus weighted OFF.

When band coherence is below 0.90, the peak is on the ±6 Hz search boundary, or more than one quarter of within-state fits reach a search edge in an iteration, the inter-edit correction is skipped. All weighted branches then return the same equal average of the shared aligned data and record a reference fallback. The underlying spectrum and frozen projection error remain evaluable. Coherence alone cannot certify the relative reference under low SNR.

## Weight maps

Compute a single residual RMS for each pair, pooling the first 512 points of both shots after subtraction of their own aligned state medians. Let `z` be pair RMS divided by the median pair RMS. Equal and all-zero residuals use uniform weights. A1 and A3 use the same residual and normalization step.

| Method | Rule |
|---|---|
| B3-new | Equal pair mass on the common aligned window |
| A1 | MSE-inspired proportional to `max(z, 0.5)^−2` |
| A3 | Huber-inspired proportional to `1.345 / max(z, 1.345)` |
| A4 | A3 with conditional hard periodic class-mass projection |
| PCARA | A4 with the analytical Kish ESS floor at `0.90 × K` |

Both edit states receive the **same** pair weights. A1 is an original MSE-inspired comparison. Invalid residuals or invalid normalized weights lead to an explicit equal fallback.

## Conditional periodic mass and ESS

For each candidate `P` in 32, 16, 8 **pairs**, count `pair_id mod P` classes on the original IDs. Choose the largest candidate with at least two pairs in every class. Project A3 weights in each class independently onto the nonnegative simplex with mass `count / K`. The projection uses a sorted threshold. If every candidate lacks support, record an A3 fallback. For a supported candidate, report counts, rank `P`, nominal free weights `K−P`, maximum class-mass residual, and effective sample size. This period is selected from calculation support. The physical RF phase table remains unverified.

For normalized constrained weights `w` and equal weights `e`, use `w′ = (1−λ)w + λe`. If `d = ||w||² − 1/K` is positive, the least shrinkage for a nominal floor `ηK` is `max(0, 1 − sqrt((1/(ηK) − 1/K)/d))`. When `d` is zero or the floor is already met, `λ = 0`. Both endpoints have the same class masses, so the mixture preserves them. Kish ESS describes weight concentration. Noise correlation and data-dependent selection are outside that identity.

Class-mass preservation controls the change in a class-stationary additive waveform. Frequency and phase correction can make a receiver-fixed artifact differ within a class. The regression fixture and evaluator-only periodic decomposition measure that limit. Clean, artifact and noise components stay on the evaluation side of the interface.

## Common outcome and release

All methods use the same window, common registration, `ON−OFF` convention, frozen waveform fitter and projection target. Compare paired successes by scenario and NA, retaining both failure counts and the attempted denominator. Zero truth has no relative error. The selected candidate and the 800-seed authorization boundary are recorded in the separate Phase 4A freeze configuration.
