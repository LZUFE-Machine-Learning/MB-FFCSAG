Fast Fuzzy Clustering via Sparse Anchor Graph with Manifold and Balance Regularizations

Description
This repository contains the official MATLAB implementation of the paper "Fast Fuzzy Clustering via Sparse Anchor Graph with Manifold and Balance Regularizations".


File Structure
text
├── main_run.m          # Main script to run the algorithm
├── data/               # Dataset folder
├── functions/          # Helper functions
│   ├── USPGE.m
│   ├── SimplexQP_ALM.m
│   ├── pdist2_fast.m
│   └── litekmeans.m
│   └── EProjSimplex
│   └── ClusteringMeasure
└── README.md


Quick Start
Open MATLAB and navigate to the code directory

Run the main script:

matlab
main_run


Parameters

You can modify the following parameters in main_run.m:

dataset_name: Dataset file name

numAnchor: Number of anchor

eta: Balance regularization parameter

xi: U^TU regularization

lambda: Manifold regularization parameter


Contact
For any questions, please contact: [wjkweb@163.com]