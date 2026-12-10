# NN-A93624
MATLAB and R analysis code for two-photon imaging of cortical oxygenation and neurovascular function in PS19 tau mice

## Overview
These are the analysis scripts used for the manuscript, not a software package. Two-photon image stacks acquired on an Olympus microscope were preprocessed in Fiji/ImageJ; the scripts here extract the reported measurements from them and compile those measurements into the per-mouse values deposited as source data. Statistical tests and the plots behind each panel were produced in Matlab and GraphPad Prism from those values, and the figures were assembled by hand in Adobe Illustrator; The statistical tests used for each experiment, with its degrees of freedom is given in Supplementary Table 1.

## Data
Source data: https://doi.org/10.6084/m9.figshare.30660971 

Raw two-photon imaging data are not deposited because of their size and are available from the corresponding author on reasonable request.


## Requirements
- MATLAB R2018a–R2024b with the Statistics and Machine Learning Toolbox
- R 4.6.0 (randomForest 4.7.1.2, ranger 0.18.0, ClassifyR 3.16.0, rstatix 1.1.0), for the behaviour scripts
- Python 3.13.5
- Fiji/ImageJ 2.16.0 with Analyze Skeleton, for capillary morphometry
- GraphPad Prism 10, for the statistical tests reported in the manuscript

Tested on macOS 14. No non-standard hardware and no GPU are required.


## Installation
Clone or download this repository and add it to the MATLAB path:

```matlab
addpath(genpath('.'))
```

Install time on a normal desktop computer: under a minute, once MATLAB is installed.

## Demo
`Figure 9/OxygenIVLevtreatmentWS1.xlsx` holds the vessel-level intravascular pO2 traces for the levetiracetam experiment and serves as the demonstration dataset (392 rows, 90 time points per trace).

From the `Figure 9` folder, run `OEF_traces_by_genotype_treatment.m`. It should print

```
Loaded 392 rows, 90 timepoints.
27 unique (mouse, treatment) combinations.
```

and write `SourceData_OEF_perMouse.csv`, `SourceData_pO2_arteriole_perMouse.csv`, `SourceData_pO2_venule_perMouse.csv` and `OEF_stats_summary.csv`, together with the trace and epoch figures. These per-mouse values are the ones deposited as
source data for Figure 9.

Run time: under a minute.

## Repository layout
Scripts are organised in one folder per figure. Scripts that read image stacks require the raw imaging data and cannot be run from the deposit; the rest read exported measurement files (`.csv`, `.xlsx`, `.mat`) as the demo, and most prompt for their input files rather than using fixed paths.

## Licence
Released under the MIT licence; see `LICENSE`.

