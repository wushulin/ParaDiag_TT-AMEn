# Paper data and figures

Open the PDFs to view the paper figures and the CSVs to inspect the results.
Paths below are relative to `wave_DATA/`. Commands are in the [main README](../README.md).

## Figures

| Figure | What it shows | CSV data | PDF |
| --- | --- | --- | --- |
| 2.1 | Unfolding singular values and TT ranks of the spatial block solutions | [spatial_unfolding_spectra.csv](example_2_1/spatial_unfolding_spectra.csv); [spatial_tt_ranks.csv](example_2_1/spatial_tt_ranks.csv) | [figure_2_1_motivation_tt.pdf](example_2_1/figure_2_1_motivation_tt.pdf) |
| 6.1 | Richardson and FGMRES residuals with their theoretical bounds | [figure_6_1_residual_bounds.csv](figure_6_1/figure_6_1_residual_bounds.csv) | [figure_6_1_residual_bounds.pdf](figure_6_1/figure_6_1_residual_bounds.pdf) |
| 6.2 | E1 AMEn sweeps at `(N,Nt)=(63,64)` | [E1_AMEn_iter.csv](tables_6_2_to_6_4/E1_AMEn_iter.csv) | [E1_AMEn_iter.pdf](tables_6_2_to_6_4/E1_AMEn_iter.pdf) |
| 6.3 | E2 AMEn sweeps at `(N,Nt)=(63,64)` | [E2_AMEn_iter.csv](tables_6_2_to_6_4/E2_AMEn_iter.csv) | [E2_AMEn_iter.pdf](tables_6_2_to_6_4/E2_AMEn_iter.pdf) |
| 6.4 | E3 AMEn sweeps at `(N,Nt)=(48,48)`, Q4 medium | [E3_AMEn_iter.csv](tables_6_2_to_6_4/E3_AMEn_iter.csv) | [E3_AMEn_iter.pdf](tables_6_2_to_6_4/E3_AMEn_iter.pdf) |

Each sweep CSV records the outer iteration, block index, sweep count, run ID, case ID, repeat ID, alpha and block tolerance.

## Tables

| Paper result | Contents | CSV data |
| --- | --- | --- |
| Example 2.1 | Three timing repeats and their summary | [raw_runs.csv](example_2_1/raw_runs.csv); [summary.csv](example_2_1/summary.csv) |
| Table 6.1, upper panel | Circulant-parameter sensitivity | [table_6_1_alpha_calibration.csv](table_6_1/table_6_1_alpha_calibration.csv) |
| Table 6.1, lower panel | Block-tolerance sensitivity | [table_6_1_eta_calibration.csv](table_6_1/table_6_1_eta_calibration.csv) |
| Table 6.2 | E1: TT-AMEn versus DST | [table_6_2_ttamen_vs_dst.csv](tables_6_2_to_6_4/table_6_2_ttamen_vs_dst.csv) |
| Table 6.3 | E2: TT-AMEn versus sparse LU | [table_6_3_ttamen_vs_sparse_lu.csv](tables_6_2_to_6_4/table_6_3_ttamen_vs_sparse_lu.csv) |
| Table 6.4 | E3: TT-AMEn versus GMRES-ILUTP | [table_6_4_ttamen_vs_gmres_ilutp.csv](tables_6_2_to_6_4/table_6_4_ttamen_vs_gmres_ilutp.csv) |
| Table 6.5 | Q2/Q4/Q8 media at a fixed grid | [table_6_5_medium_ttamen_vs_gmres_ilutp.csv](table_6_5/table_6_5_medium_ttamen_vs_gmres_ilutp.csv) |

Times are medians of three repeats, in seconds. Storage is in GiB.
For Table 6.1, Iter, Time and RelRes correspond to `outer_iterations_representative`, `time_median` and `final_true_relative_residual`.
The Condition entry tests `3*(Nt+2)^(3/2)*alpha + 2*alpha^(-(Nt-1)/Nt)*eta_target <= 1`.
For Table 6.3, `resource_skipped` corresponds to RS in the paper.
Timing, storage and rank definitions are in [REPRODUCIBILITY.md](../REPRODUCIBILITY.md).

