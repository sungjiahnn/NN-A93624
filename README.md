# NN-A93624
MATLAB and R analysis code for two-photon imaging of cortical oxygenation and neurovascular function in PS19 tau mice

These are the analysis scripts used for the manuscript, not a software package. They take the measurements exported from the imaging software and produce the per-panel values deposited as source data; the figures were assembled from those values in GraphPad Prism and Adobe Illustrator.

Source data: https://doi.org/10.6084/m9.figshare.30660971 Raw two-photon imaging data are not deposited because of their size and are available from the corresponding author on reasonable request.

Statistics were run in GraphPad Prism [10]. The test used for each panel, with its degrees of freedom and exact statistics, is in Supplementary Table 1.

Requirements
MATLAB R2018a–R2024b with the Statistics and Machine Learning Toolbox
R 4.6.0 (randomForest 4.7.1.2, ranger 0.18.0, ClassifyR 3.16.0, rstatix 1.1.0), for the behaviour scripts
Python 3.13.5
Fiji/ImageJ [2.16.0] with Analyze Skeleton, for capillary morphometry

Tested on [macOS 14]. No special hardware. Install: add this folder to the MATLAB path (addpath(genpath('.'))), under a minute.
