# Inexact TT-AMEn ParaDiag Preconditioner for Wave Problems

This repository contains the MATLAB code and numerical data for the paper
*Inexact TT-AMEn ParaDiag Preconditioner for Wave Problems* by Qiong Xia and Shu-Lin Wu.

## Main folder

| MATLAB file | Purpose |
| --- | --- |
| [run_example_2_1.m](run_example_2_1.m) | Record the timings for Example 2.1 and the block compression data for Figure 2.1. |
| [run_parameter_study.m](run_parameter_study.m) | Vary the circulant parameter and block tolerance for Table 6.1. |
| [run_experiments.m](run_experiments.m) | Run Examples 1-3, the coefficient complexity study, or the residual bound experiment in Section 6. |
| [plot_figure_2_1.m](plot_figure_2_1.m) | Plot the normalized singular values and TT ranks of the spatial block solutions in Figure 2.1. |
| [plot_figure_6_1.m](plot_figure_6_1.m) | Plot the Richardson and FGMRES residuals and their theoretical bounds in Figure 6.1. |
| [run_full_reproduction.m](run_full_reproduction.m) | Run the algebraic tests and all experiments in the paper. |
| [run_quick_checks.m](run_quick_checks.m) | Run the algebraic tests via [run_tests.m](run_tests.m). |
| [resume_run.m](resume_run.m) | Continue an interrupted experiment. |
| [finish_run.m](finish_run.m) | Validate completed runs and export the tables and figures. |
| [build_example_2_1_outputs.m](build_example_2_1_outputs.m) | Export the statistics for Example 2.1. |
| [build_figure_6_1_output.m](build_figure_6_1_output.m) | Export the residual and bound curves for Figure 6.1. |
| [build_comparison_outputs.m](build_comparison_outputs.m) | Export the solver comparisons for Tables 6.2-6.4. |
| [build_medium_outputs.m](build_medium_outputs.m) | Export the coefficient complexity results for Table 6.5. |

## Folders

- [config](config/) contains the numerical settings and parameter ranges.
- [src](src/) contains the solvers, preconditioners, and plotting routines. The [MATLAB file guide](src/README.md) describes all 93 project MATLAB files.
- [external](external/) contains TT-Toolbox.
- [tests](tests/) contains the algebraic tests.
- [wave_DATA](wave_DATA/README.md) provides the figures and numerical data reported in the paper.

## Reproduce the experiments

Run the commands below from the repository root in MATLAB R2025a. The experiment drivers load the bundled TT-Toolbox automatically.
Tables are saved in `results/paper_tables/` and figures in `results/paper_figures/`.

| Paper result | MATLAB command | Experiment | Output filename(s) |
| --- | --- | --- | --- |
| Example 2.1; Figure 2.1 | `run_example_2_1` | Basic wave problem: timings and block-solution compression | `example_2_1_timing.csv`; `figure_2_1_motivation_tt.pdf` |
| Table 6.1, upper panel | `run_parameter_study('calibrate_alpha')` | Circulant-parameter sensitivity | `table_6_1_alpha_calibration.csv` |
| Table 6.1, lower panel | `run_parameter_study('calibrate_eta')` | Block-tolerance sensitivity | `table_6_1_eta_calibration.csv` |
| Table 6.2; Figure 6.2 | `run_experiments('E1')` | Regular cube: TT-AMEn versus DST | `table_6_2_ttamen_vs_dst.csv`; `E1_AMEn_iter.pdf` |
| Table 6.3; Figure 6.3 | `run_experiments('E2')` | L-shaped prism: TT-AMEn versus sparse LU | `table_6_3_ttamen_vs_sparse_lu.csv`; `E2_AMEn_iter.pdf` |
| Table 6.4; Figure 6.4 | `run_experiments('E3')` | Four-term heterogeneous medium: TT-AMEn versus GMRES–ILUTP | `table_6_4_ttamen_vs_gmres_ilutp.csv`; `E3_AMEn_iter.pdf` |
| Table 6.5 | `run_experiments('Q')` | Two-, four- and eight-term media at a fixed grid | `table_6_5_medium_ttamen_vs_gmres_ilutp.csv` |
| Figure 6.1 | `run_experiments('figure_6_1')` | Richardson and FGMRES residual bounds | `figure_6_1_residual_bounds.csv`; `figure_6_1_residual_bounds.pdf` |

To run selected examples together, use, for example, `run_experiments('E1','E3')`.
With no arguments, this driver runs E1, E2, E3 and Q.
New results are written to `results/`; `wave_DATA/` holds the supplied paper results.

## View or redraw the supplied results

The [data index](wave_DATA/README.md) links every paper figure and table to its PDF or CSV. These files can be viewed directly.

To redraw Figure 2.1, run `plot_figure_2_1`. To redraw Figure 6.1, run `plot_figure_6_1`.
Both commands read `wave_DATA/` and write PDF and PNG files to `results/paper_figures/`.
Figures 6.2–6.4 are supplied as PDFs with the corresponding sweep counts in CSV format.
The E1, E2, and E3 drivers call [plot_amen_sweeps.m](src/output/plot_amen_sweeps.m) to plot the AMEn sweeps per transformed block at each FGMRES iteration from the run records.

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for numerical settings and measurement definitions and [LICENSE](LICENSE) for the project license.
