# Zebrafish visual motor response analysis

This repository includes the study scripts for Figure 7 and Supplementary Figure 4 and a runnable example using **synthetic data only**. The example tests the code. It cannot reproduce the study results or establish a treatment effect.

## Run the synthetic example

1. Choose **Code → Download ZIP** and extract the entire folder.
2. Open [run_example.R](run_example.R) in RStudio and click **Source**, or run `Rscript run_example.R` from the repository root.
3. Check the console for **PASS - synthetic analysis completed**. The example uses only standard R packages and was tested with R 4.5.0.

The script creates `synthetic_output/` with a four-panel PDF and five CSVs containing normalized displacements, curves, window means, rank tests and peaks. Each run creates a new folder. The tracking-duration exclusions reported in the console are intentional test cases.

## Synthetic inputs

[generate_synthetic.R](generate_synthetic.R) creates the inputs from a fixed seed without reading experimental files. Every group uses the same simulated response model. The labels and time bins follow the study design. All IDs, movement records, light measurements and tracking durations are artificial. Each group has **three simulated larvae in total**, one per simulated plate.

| File | Design | Simulated larvae |
| --- | --- | ---: |
| [Figure7_synthetic.csv](synthetic_data/Figure7_synthetic.csv) | Each drug series has WT, mutant and treated mutant groups. Two additional dose groups contribute only to normalization. | 33 |
| [VMR_S4_synthetic.csv](synthetic_data/VMR_S4_synthetic.csv) | WT, 19ins and 20ins in fish water | 9 |

Each row represents one second. The dark reference spans bins 1740–1799, and the light-off interval spans 5340–5460, with light-off at bin 5400. The generator inserts short tracking durations to test the 0.9 s filter. ART omits tracking duration to exercise the separate recording format.

The example checks every input against the generator. To regenerate the two CSVs in a fresh folder, run the following from the repository root in R.

```r
source("generate_synthetic.R")
write_synthetic("new_inputs")
```

## What the example tests

The runner loads the normalization functions directly from both original scripts and supplies synthetic inputs in memory. It checks displacement curves against the Supplementary Figure 4 curve function and uses the Figure 7 Dunn test function. It also calculates per-larva window means, Kruskal–Wallis tests and peak measurements. The test excludes full-cohort checks, manuscript layouts, workbook exports and Hotelling’s T² profile tests. The longer profile windows require more observations.

## Full analysis scripts

- [Figure7.R](full_analysis/Figure7.R) requires `openxlsx`, `Hotelling` and `corpcor`.
- [VMR_S4.R](full_analysis/VMR_S4.R) requires `openxlsx`.

Both scripts are identical to those used for the full analysis. Cohort sizes and quality-control checks in the scripts refer to the study design and do not apply to the synthetic files. The experimental measurements and study outputs are not included.

To run a full analysis with the corresponding study inputs, place its script next to its `tracking/` directory. Both analyses require a well light intensity table, plate maps and tracking records. Figure 7 also requires `Figure7_data.csv` alongside the script. Open the script in RStudio and click **Source**. To run the synthetic example, use only `run_example.R` as described above.
