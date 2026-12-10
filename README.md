# Leaf morphometrics of *Pterogonidium pulchellum* from Taiwan

This repository contains the data and R scripts for the leaf morphometric analysis of voucher C.-H. Sun 2954. The dataset comprises 20 leaves from one voucher, with 10 primary shoot leaves and 10 secondary shoot leaves.

## Data and code

- [Calibrated TIFF image](Appendix_A2_R_Workflow/Sun2954.tiff)
- [ImageJ reference measurements](Appendix_A2_R_Workflow/reference_Table_A1.csv)
- [Paired ImageJ and R measurements for Table A1](Appendix_A2_R_Workflow/Table_A1_paired_comparison.csv)
- [R analysis script v0.2.0](Appendix_A2_R_Workflow/leaf_morphometrics.R)
- [Run script](Appendix_A2_R_Workflow/run_sun2954.R)
- [R session information](Appendix_A2_R_Workflow/session_info.txt)

## Reproduce the analysis

The analysis used R 4.5.1 with `tiff` 0.1-12 and `EBImage` 4.52.0. From the repository root, run:

```sh
cd Appendix_A2_R_Workflow
Rscript run_sun2954.R
```

The script writes the measurements, paired comparisons, and quality-control figures to `Sun2954_R_vertical_20`. See the [workflow notes](Appendix_A2_R_Workflow/README.txt) for details.

## Licensing

- The two R scripts, [`leaf_morphometrics.R`](Appendix_A2_R_Workflow/leaf_morphometrics.R) and [`run_sun2954.R`](Appendix_A2_R_Workflow/run_sun2954.R), are licensed under the [MIT License](LICENSE).
- The calibrated TIFF image and both CSV files are licensed under [CC BY 4.0](LICENSE-DATA.md).
