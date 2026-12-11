# Reproducing the public checks

The release check ran on Windows x64 with CPython **3.12.14** and pip **25.0.1**, using a newly extracted source tree and a newly created virtual environment with the user site disabled. The 12 locked wheels were fetched from PyPI. Installation into the clean environment used the wheel cache with `--no-index` and `--require-hashes`. `pip check` reported no broken requirements. [Wheel and license inventory](DEPENDENCY_PROVENANCE.csv)

Run the following from the extracted release root. For a fresh Windows x64 environment, the online setup below uses the same wheel hashes. On a different platform use `simulation/requirements.txt` for the directly pinned dependencies.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -I -m pip --isolated install --require-hashes -r requirements-win-py312.txt
python -I -m pip --isolated check
```

| Suite | Result |
| --- | ---: |
| Simulation | 25 passed |
| Phase 4A methods | 11 passed |
| Phase 4B statistics | 3 passed |
| Phase 4C adapter | 4 passed |

```text
python -B -m unittest discover -s simulation/tests -v
python -B -m unittest discover -s phase4a/tests -v
python -B -m unittest discover -s phase4b/tests -v
python -B -m unittest discover -s phase4c/tests -v
python -B -m phase4a.development --smoke --dev configs/phase3b_development.json --settings configs/phase4a_development.json --out work/analytical_smoke
python -B -m examples.plot_analytical_smoke --config configs/phase3b_development.json --smoke work/analytical_smoke --out work/demo_figures
```

The smoke produced **40 method–window records from four analytical realizations**, with **zero failures and zero independent seeds executed**. The plotting command uses those results and the same analytical fixtures. Use a new output directory if the smoke directory already exists. Full physical-basis simulation and real-data processing depend on separately obtained materials. [Technical notes](TECHNICAL_NOTES.md)
