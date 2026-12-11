# MRS-ATO

[简体中文](README.zh-CN.md)

**Magnetic Resonance Spectroscopy Acquisition-Time Optimization**

MRS-ATO began as an MRS course project. I wanted to know how cutting the number of acquisitions affects a fitted GABA-edited spectrum. It grew into an independent signal-processing project, with a simulation that has known truth and an adapter for retrospective Siemens TWIX windows.

## What I wanted to find out

- How do shorter acquisition windows affect SNR and fit consistency?
- Under a shared frequency and phase reference, when does robust pair weighting help compared with equal weighting and a strong MSE-inspired baseline?
- Do changes that help synthetic data carry over to exploratory real-data comparisons?

## How it works

```text
Analytical simulation or local coil-combined Siemens FIDs
  → select the acquisition window and preserve ON/OFF pairs
  → shared frequency and phase registration
  → equal or shared-pair weighting
  → OFF, ON and DIFF spectra
  → waveform projection error in simulation or within-scan fit consistency in real data
```

B3-new averages equally after common-reference registration. A1 uses shared-pair MSE-inspired weights. A3 uses shared-pair Huber-inspired weights and remains the frozen candidate. The periodic constraint (A4) and the ESS guard (PCARA) stay in the code as historical ablations. The original Osprey workflow remains an end-to-end reference for the local real-data comparison.

## What I found

I used **160 development realizations** and **800 independent simulation realizations**. The independent benchmark evaluated five methods on four acquisition windows per realization, for **16,000 method–window combinations**.

- In independent simulations with sparse corruption, A3 reduced projection NRMSE by **9.1–18.6%** relative to equal averaging across the four NA levels.
- A3 did not consistently outperform A1. The periodic constraint and ESS guard did not show a consistent incremental benefit.
- The real-data adapter worked in an exploratory analysis of five Siemens acquisitions and 35 retrospective windows. At NA 256, A1 had a smaller absolute GABA+MM30 deviation from its own full-window fit than A3 did from its own in four of five acquisitions. This evaluation did not establish superiority over native Osprey.
- The experiments provide no evidence of improved clinical accuracy or a uniform reduction in scan time.

## Try the analytical demo

Use Python 3.12. Install the pinned direct dependencies from the source root. The [Windows x64 wheel lock](requirements-win-py312.txt) records the exact dependency set used for release verification.

```text
python -m venv .venv
# Activate .venv using your shell's usual command.
python -m pip install -r simulation/requirements.txt
python -B -m phase4a.development --smoke --dev configs/phase3b_development.json --settings configs/phase4a_development.json --out work/analytical_smoke
python -B -m examples.plot_analytical_smoke --config configs/phase3b_development.json --smoke work/analytical_smoke --out work/demo_figures
```

Use a new output directory for each run. The public demo uses **four analytical realizations and 40 method–window records**. The figures show an analytical spectrum, a corrupted transient and its pair weights, and the smoke-run errors. The headline findings above come from the separate independent benchmark.

![Clean analytical ON, OFF and difference spectra](examples/figures/01_analytical_spectra.png)

[Corrupted transient and pair weights](examples/figures/02_analytical_pair_weights.png) · [Analytical smoke benchmark](examples/figures/03_analytical_smoke.png)

## Source layout

| Path | Contents |
|---|---|
| `simulation/` | Analytical fixtures, signal simulation, waveform fitting and metrics |
| `phase4a/` | Common-reference registration and shared-pair weighting |
| `phase4b/` | Independent runner and paired statistical summaries |
| `phase4c/`, `matlab_engine/` | Local Siemens adapter, qualification and fit bridge |
| `configs/`, `examples/`, `docs/` | Settings, analytical figures and technical notes |

## Checks and limits

The release checks passed **43 automated tests** and the **40-record analytical smoke** in a clean Python 3.12 environment. The commands, actual versions and wheel hashes are recorded separately. [Reproducibility](docs/REPRODUCIBILITY.md) · [Technical notes](docs/TECHNICAL_NOTES.md)

The full Siemens-basis benchmark and human-data analysis require separately obtained local materials. The real-data workflow needs approved acquisitions and matched water, MATLAB, the pinned Osprey/FID-A checkout, and a separately obtained LCModel executable, basis and CONTROL files. Clinical accuracy and scan-time recommendations remain outside the evidence from this retrospective study. [Dependency and source notices](docs/DEPENDENCIES.md)

## License

The project source and accompanying documentation are released under the [MIT License](LICENSE), copyright © 2026 Gaoyi Tong. External tools and materials retain their own terms.

## References and acknowledgements

Thanks to the course instructors and researchers who make their methods and tools available. The project draws on [Big GABA](https://doi.org/10.1016/j.neuroimage.2017.07.021), [Osprey](https://doi.org/10.1016/j.jneumeth.2020.108827), [FID-A](https://doi.org/10.1002/mrm.26091), [robust spectral registration](https://doi.org/10.1002/nbm.4368) and [LCModel](https://www.lcmodel.com/lcmodel.shtml).
