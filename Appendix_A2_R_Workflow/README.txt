Appendix A2. R workflow for Sun 2954 leaf morphometrics

This archive accompanies Table A1 and Appendix A2. It contains the v0.2.0
R source, the calibrated input image, the ImageJ reference values, and the
leaf-by-leaf results underlying Table A1.

Run from the extracted folder in a terminal:

    Rscript run_sun2954.R

In RStudio, set the working directory to the extracted folder and source
run_sun2954.R. The analysis requires the tiff and EBImage packages.
The supplied run used R 4.5.1, tiff 0.1-12, and EBImage 4.52.0.
See session_info.txt for the full recorded R environment.

The script executes three geometric checks, then analyzes 10 primary shoot
leaves and 10 secondary shoot leaves in Sun2954.tiff. The calibration is
301.5 pixels per 0.5 mm. Widths are sampled at the midpoints of 20 equal
vertical sections per leaf. Outputs are written to Sun2954_R_vertical_20.
To repeat the run from the same folder, select a fresh output directory in
run_sun2954.R or move the previous output folder.

Files
run_sun2954.R                Entry point with the specimen-specific settings
leaf_morphometrics.R         v0.2.0 measurement and plotting functions
Sun2954.tiff                 Calibrated TIFF used as algorithm input
reference_Table_A1.csv       Reference input. The script reads the manual_ columns
                             and ignores the earlier python_ columns.
Table_A1_paired_comparison.csv  Full-precision R and ImageJ pairs and R minus ImageJ
session_info.txt             Recorded R and package versions

MD5 for Sun2954.tiff: b3f23df8688814e5c262ce25f53bb188
