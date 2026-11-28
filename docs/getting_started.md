# Getting Started

This tutorial walks through a complete Brain Street View workflow: finding
experiments, downloading data, and producing publication-ready figures of
projection patterns to the striatum.

## Prerequisites

Install the package (Python 3.10–3.12). A fresh conda environment is recommended:

```bash
conda create -n bsv python=3.11
conda activate bsv
pip install brain-street-view
```

Set your folders once. Every later call picks them up:

```python
import bsv

bsv.set_paths(
    atlas='/path/to/allenCCF',  # atlas files are auto-downloaded here on first use (~2.4 GB)
    cache='/path/to/cache')     # where Allen API projection data will be cached
```

To make this permanent, set the `BSV_ATLAS_PATH` and `BSV_CACHE_PATH` environment
variables instead.

The Allen CCF atlas files are downloaded automatically the first time a plotting function is called.
You can also download them manually from [figshare](https://figshare.com/articles/dataset/Modified_Allen_CCF_2017_for_cortex-lab_allenCCF/25365829).

## Step 1: Find and load experiments

Query the Allen API for anterograde tracing experiments injected in one or
more brain regions, and download their projection density volumes. Here we
use injections in primary visual cortex (VISp) and lateral visual cortex
(VISl):

```python
proj = bsv.load(
    source=['VISp', 'VISl'],   # injection region acronyms
    mouse_line='',             # '' = all transgenic lines
    primary_injection=True)    # only primary injection sites

print(proj)
# <bsv.Projections: ... experiments from VISp, VISl; 1 group(s); normalization='injectionVolume'>
```

Data is downloaded once from the Allen API and cached locally for future runs.
To restrict to wild-type mice only, pass ``mouse_line='0'``.

`proj` holds everything the later steps need:

| Attribute | Content |
|---|---|
| `proj.data` | ndarray (AP x DV x ML x groups): averaged projection fluorescence volumes |
| `proj.injection_summary` | dict of lists: injection metadata per experiment (coordinates, volumes, etc.) |
| `proj.region_info` | dict: per-experiment region and group metadata |
| `proj.experiment_ids` | the experiments that were loaded |
| `proj.individual` | per-experiment volumes (only with `load_all=True`) |

By default each experiment is divided by its injection volume
(``normalization='injectionVolume'``); pass ``normalization='none'`` for raw
values.

## Step 2: Visualize projections in 2D

Plot the mean projection density to the caudate putamen (CP) across 10
evenly spaced coronal slices:

```python
(proj_array,    # ndarray (n_bins x n_bins [x groups] x n_slices): binned projection density per slice
 proj_coords    # list of bin edge arrays: spatial coordinates of each slice panel
) = proj.plot(
    'CP',              # target region acronym to visualize
    slices=10,         # number of evenly spaced slices to display
    pixels=15,         # number of 2D histogram bins per axis per slice (bin size adapts to region extent)
    plane='coronal',   # 'coronal' or 'sagittal'
    smoothing=2)       # Gaussian smoothing sigma in bins (0 for none)
```

All of these have defaults, so ``proj.plot('CP')`` gives the same figure.
Each panel shows the mean projection density within the CP boundary, with
darker values indicating stronger projections. Change ``plane='sagittal'``
for a sagittal view.

## Step 3: 3D rendering

Overlay injection sites on a transparent isosurface of the target region:

```python
proj.plot_3d('CP', animate=True)
```

In a Jupyter notebook this returns a rotating HTML animation. Set
``animate=False`` to get a static matplotlib figure instead.

## Step 4: Threshold significant projections

Identify voxels with strong projection signal using a percentile threshold:

```python
proj.threshold('CP', 90, method='percentile')
```

Other methods: ``'absolute'`` (raw density cutoff), ``'zscore'``, or
``'relative'`` (fraction of maximum).

## Step 5: Compare grouped regions

Group source regions and visualise one row per group:

```python
grouped = bsv.load(
    source=['VISp', 'VISl', 'VISal', 'VISam', 'VISpl', 'VISpm'],
    groups=[1,      2,      2,       3,       3,       3])

grouped.plot('CP')
```

Use ``separate=True`` instead of ``groups`` for one row per source region.

## In MATLAB

The same workflow, with the folders remembered across MATLAB sessions:

```matlab
bsv.setPaths('Atlas', '/path/to/allenCCF', 'Cache', '/path/to/cache');

proj = bsv.load({'VISp', 'VISl'});
bsv.plot(proj, 'CP')
bsv.plot3D(proj, 'CP')
bsv.threshold(proj, 'CP', 90)

grouped = bsv.load({'VISp', 'VISl', 'VISal'}, 'Groups', [1, 2, 2]);
bsv.plot(grouped, 'CP')
```

## Next steps

- See {doc}`striatum_analysis` for CP/NAc subregion breakdown
- See {doc}`examples` for published research use-cases
- See {doc}`api` for the full API reference, including the step-by-step
  functions that `bsv.load` and `proj.plot` call underneath
