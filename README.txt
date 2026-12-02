Burgers and exact oscillator reproducibility materials

main_full/ contains the exported original numerical tables.
replicate_49331/ contains the exported replication tables used in this manuscript.
meta.csv and scenarios.csv record each archived configuration and fault scenario.
Matlab/ contains the original ReportFix code and the supplementary implementation.
The individual CSV timing values describe the recorded runs and depend on hardware.

Use MATLAB R2025a. Set MATLAB's working directory to the chosen implementation.
For the original experiment, use Matlab/original/RUN_CSF_BURGERS.m with profile main.
For supplementary runs, use Matlab/supplement/RUN_CSF_SUPPLEMENT.m.
That README also documents an optional check against the original results.mat
archive and a script to reconstruct the original spatial illustration.

The paper's equal-gain exact oscillator scan is in oscillator_equal_gain_scan.csv.
Regenerate the exact scan and its PDF with Python, NumPy, and Matplotlib:
  python build_oscillator_scan.py oscillator_certification.pdf oscillator_equal_gain_scan.csv

Regenerate the cross-split LaTeX tables into an existing manuscript source folder:
  python build_experiment_tables.py main_full replicate_49331 manuscript_folder

Both Python scripts run from this reproducibility directory with the listed paths.
