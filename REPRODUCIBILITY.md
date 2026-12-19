# Numerical settings and measurements

Commands and paper outputs are listed in [README.md](README.md).

## Parameter files

- [config/paper_settings.m](config/paper_settings.m): grids, tolerances, TT-AMEn settings, reference solvers and resource limits.
- [config/parameter_study_settings.m](config/parameter_study_settings.m): parameter values and grids for the sensitivity studies.

The experiment drivers use these settings by default.

## Timing

- Each experiment warms up each backend once, then times three repetitions per performance case. Reported times are medians.
- Paper timings use eight computational threads.
- Total time includes solver preparation and outer iteration. Problem/RHS assembly, reference solutions, plotting and file output are excluded.
- Step-(b) time includes shifted-block construction, solution and the original-block residual check.

## Reported quantities

- **Speedup:** reference-solver median total time divided by TT-AMEn median total time.
- **Step-(b) storage:** persistent solver arrays plus the largest additional single-block workspace, in GiB. This is an estimate of array storage.
- **TT ranks:** statistics of each accepted nonzero block solution's maximum internal TT rank, using the successful repeat closest to the median total time.
- **RS:** sparse LU was skipped because its estimated factor storage exceeded the single-factor memory limit. The estimate is implemented in [prepare_step_classical.m](src/step_solvers/prepare_step_classical.m); its limits are set in `config/paper_settings.m`.
