# BioSensor Python Pipeline v0.2.0 — release notes

This version publishes an independent **Python companion** to the *Scientific Reports* research code, not a new inference or a replacement for the frozen MATLAB analysis.

## Included

- Notebook 01: synthetic pre-calibrated Excel-to-feature demonstration (not raw Cytation calibration).
- Notebook 02: plot archived MATLAB posterior/PPC files when corresponding original MAT inputs are provided.
- Notebook 03: illustrative three-state activating FdeR model (not a fit to paper data).
- Notebook 04: five-state, eleven-parameter Python forward port of the final FdeR model and correlated 6D/3D likelihood.
- Notebook 05: 2025 de-repression candidate with explicitly limited historical provenance.
- Optional new simplified-model fit tool; distinct from the original 11D VBMC analysis.

The archived MATLAB-to-Python comparison at the initial seed and frozen posterior median comprised 24 feature values (maximum relative error 6.6782e-6) and two log-posterior values (maximum absolute error 0.00049581). It was **not** a new posterior fit.

## Related public archives

- Frozen paper research-code v1.0.0: https://doi.org/10.5281/zenodo.24942535
- Experimental/numerical dataset v1.0.0: https://doi.org/10.5281/zenodo.24950282
- BioSensor Feature Studio v1.0.0: https://doi.org/10.5281/zenodo.23461067

The original three FdeR workbooks correspond to Experiment7 → Exp1, Experiment9 → Exp2, Experiment8 → Exp3. They are **not included** in the Python source repository. Historical MATLAB `MEFLcell` denotes MEFL per equivalent particle (MEFL/Part); notebook 01's synthetic input uses legacy `MEFL/cell` labelling and does not perform raw instrumental calibration.

## How to publish

1. Apply the patch and commit to `main` as `Prepare Python Pipeline v0.2.0 release metadata`.
2. Verify GitHub Actions on that commit.
3. Enable `sb2cl/biosensor-python-pipeline` under Zenodo → GitHub.
4. Create the GitHub release with tag `v0.2.0` and title `BioSensor Python Pipeline v0.2.0 — mechanistic models and validation notebooks`.
5. Confirm the new version-specific Zenodo DOI and citation metadata. Do **not** reuse either Scientific Reports DOI or the Feature Studio DOI as this software's DOI.
