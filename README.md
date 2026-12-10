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

Two demonstrations are included, so the code can be checked with either MATLAB or R.

**MATLAB — Figure 9.** `Figure 9/OxygenIVLevtreatmentWS1.xlsx` holds the vessel-level intravascular pO2 traces for the levetiracetam experiment (392 rows, 90 time points per trace). From the `Figure 9` folder, run `OEF_traces_by_genotype_treatment.m`. It should print

```
Loaded 392 rows, 90 timepoints.
27 unique (mouse, treatment) combinations.
```

and write `SourceData_OEF_perMouse.csv` and the other per-mouse tables, which are the values deposited as source data for Figure 9. Run time: under a minute.

**R — Extended Data Figure 3.** `Extended Data Figure 3/HomeCage/` holds the HomeCageScan exports and `meta_Master_HomeScan.xlsx`. Run `HomeCageScan_randomforest.R` from that folder; it writes the `SourceData_EDFig3f/3g/3h` tables and the corresponding plots. Run time: 2 minutes, on a Linux workstation (Ubuntu 24.04.5 LTS, x86_64, R 4.6.0), with the cross-validation running on the 4 cores set in the script. Most of that time is spent on the 500 random-forest permutations and the
repeated cross-validation. 

## Repository layout
Scripts are organised in one folder per figure. Scripts that read image stacks require the raw imaging data and cannot be run from the deposit; the rest read exported measurement files (`.csv`, `.xlsx`, `.mat`) as the demo, and most prompt for their input files rather than using fixed paths.

## Licence
Released under the MIT licence; see `LICENSE`.

