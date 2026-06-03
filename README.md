# SASHIMI: Spatial Analysis for Segmented Histopathology Images: Methods and Implementation

SASHIMI is a browser-based framework for exploratory spatial analysis of segmented histopathology images using point pattern data, marked point pattern data, spatial statistics, and topological data analysis.

## Description

**SASHIMI** analyzes cell-level coordinates and cell-type annotations extracted from segmented histopathology images. After nuclei or cells have been segmented and classified, the resulting data can be represented as point pattern, where each point corresponds to a cell location. When cell-type labels are included, the same data are treated as a marked point pattern, allowing spatial relationships between different cell types to be studied directly.

The framework is designed for exploratory analysis and feature extraction from tumor microenvironment data. It computes spatial and topological descriptors that summarize cell-type abundance, clustering, segregation, local proximity, and higher-order tissue organization. For example, cross-type spatial functions can be used to describe tumor–immune or stromal–immune proximity across distance, while topological summaries can describe connected components and loops formed by selected cell populations.

SASHIMI produces two main types of outputs. Functional outputs describe distance-dependent spatial behavior, such as Ripley’s K-function, L-function, G-function, J-function, pair correlation function, and their cross-type variants. Scalar outputs summarize spatial autocorrelation, areal similarity, and topological structure, including measures such as Moran’s I, Geary’s C, similarity indices, and persistence-diagram summaries.

SASHIMI does not operate directly on raw whole-slide images. It assumes that segmentation and cell classification have already been performed, and uses the resulting coordinate-label table as input.

### Features

* **Spatial Summary Statistics**: Computes distance-based point pattern summaries, including K-, L-, G-, F-, J-, pair correlation, and mark connection functions. These functions describe clustering, inhibition, nearest-neighbor structure, and cross-type spatial interaction.

* **Areal Data Indices**: Converts continuous point patterns into grid-based representations and computes spatial autocorrelation and similarity measures. These features summarize regional cell-type aggregation, dispersion, and compositional overlap across tissue regions.

* **Topological Features**: Computes persistent-homology-based summaries using witness complexes. These features describe connected components and loops across spatial scales and provide information that is not captured by pairwise distance summaries alone.

## System Requirements

This framework requires the following software dependencies.

R Environment (v4.5.1+)

```r
library(spatstat)  # version >= 3.3
library(dispRity)  # version >= 1.9
library(spdep)     # version >= 1.3
library(dplyr)     # version >= 1.1.4
```

Python Environment (v3.11+)

```python
import pandas as pd        # version >= 2.3
import numpy as np         # version >= 2.2.0
import matplotlib.pyplot as plt  # version >= 3.10

from matplotlib.colors import ListedColormap
from scipy import ndimage
from scipy.ndimage import distance_transform_bf
from scipy.stats import gaussian_kde

import gudhi               # version >= 3.11
```

## Web page

The SASHIMI web application is available at:

https://lce.biohpc.swmed.edu/sashimi/

The website presents an online interface for spatial analyses. The workflow follows:

1. Upload one or two point-pattern CSV files.
2. Select a spatial feature for computation.
3. Visualize and download the computed results.

## Input/Output Specifications

### Standardized Input Format

All feature modules accept a CSV file containing cell-level spatial coordinates and cell-type annotations.

| Column | Type   | Description                                                           |
| ------ | ------ | --------------------------------------------------------------------- |
| `x`    | float  | X-coordinate of cell centroid                                         |
| `y`    | float  | Y-coordinate of cell centroid                                         |
| `type` | string | Cell classification, such as `immune`, `stromal`, `tumor`, or `other` |

The cell-type column does not strictly need to be named `type`; custom column names are supported in the analysis interface.

**File Requirements:**

* Format: CSV
* Maximum size: 4 MB per file
* Input data must should be preprocessed/segmented beforehand. 

### Output Specifications

Computed features are returned in tabular form and can be downloaded as CSV files from the web interface.

#### Areal Data

* **Format**: 1 × m DataFrame
* **Content**: Scalar spatial autocorrelation and similarity indices computed from grid-level tissue representations
* **Example metrics**: Moran’s I, Geary’s C, quadrat count statistic, cosine similarity, Morisita-Horn index

#### Functional Data

* **Format**: 500 × 3 DataFrame
* **Content**: Distance-indexed spatial functions evaluated over a regular grid of distance values
* **Example metrics**: K-function, L-function, G-function, J-function, pair correlation function, cross-type spatial functions

#### Topological Data

* **Format**: 1 × m DataFrame
* **Content**: Scalar summaries of persistence diagrams computed from witness complexes
* **Example metrics**: Number of H0/H1 features, birth-time summaries, death-time summaries, lifetime summaries

## Repository Structure

```
SASHIMI/
├── src/                            # Core computational modules
│   ├── features/
│   │   ├── areal.R                # Areal data indices
│   │   ├── functional.R           # Spatial summary statistics
│   │   └── topological.py         # Topological features
│   └── utils/
│       └── helpers.R              # Helper functions
│
├── data/                          # Input datasets
│   ├── example_point_patternA.csv # Example point pattern data
│   ├── example_point_patternB.csv
│   ├── example_imageA.png
│   └── example_imageB.svg         # Visualization of example data
│    
├── examples/                      # Usage examples and workflows
│   ├── workflows/
│   │   ├── 01_areal_functional_workflow.R
│   │   └── 02_topological_workflow.ipynb
│   └── outputs/                   # Example outputs
│       ├── example_A_areal.csv
│       ├── example_A_K_function.csv
│       ├── example_B_topological.csv
│       └── example_B_topological_by_dimension.csv       
│
├── README.md
├── LICENSE
└── DESCRIPTION                  
```

