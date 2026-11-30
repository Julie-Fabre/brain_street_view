# Getting Started

This page takes you from nothing to a set of figures: finding experiments,
downloading them, and plotting how visual cortex projects to the striatum.

## Before you start

Install the package (Python 3.10–3.12). We recommend a fresh conda environment:

```bash
conda create -n bsv python=3.11
conda activate bsv
pip install brain-street-view
```

Then tell Brain Street View where to keep its files. You only do this once per
session; every later call uses these folders:

```python
import bsv

bsv.set_paths(
    atlas='/path/to/allenCCF',  # the atlas is downloaded here the first time you plot (~2.4 GB)
    cache='/path/to/cache')     # downloaded projection data is kept here
```

To avoid typing this every time, set the `BSV_ATLAS_PATH` and `BSV_CACHE_PATH`
environment variables instead.

You don't need to fetch the atlas yourself. If you would rather, it is on
[figshare](https://figshare.com/articles/dataset/Modified_Allen_CCF_2017_for_cortex-lab_allenCCF/25365829).

## Step 1: Find and load experiments

`bsv.load` asks the Allen database for tracing experiments with an injection in
the regions you name, and downloads the projection data for each. Here we use
injections in primary visual cortex (VISp) and lateral visual cortex (VISl):

```python
proj = bsv.load(
    source=['VISp', 'VISl'],   # injection region acronyms
    mouse_line='',             # '' = all transgenic lines
    primary_injection=True)    # only primary injection sites

print(proj)
# <bsv.Projections: ... experiments from VISp, VISl; 1 group(s); normalization='injectionVolume'>
```

The download only happens once; later runs read from your cache folder. To use
wild-type mice only, pass ``mouse_line='0'``.

`proj` holds everything the later steps need:

| Attribute | Content |
|---|---|
| `proj.data` | ndarray (AP x DV x ML x groups): averaged projection fluorescence volumes |
| `proj.injection_summary` | dict of lists: injection metadata per experiment (coordinates, volumes, etc.) |
| `proj.region_info` | dict: per-experiment region and group metadata |
| `proj.experiment_ids` | the experiments that were loaded |
| `proj.individual` | per-experiment volumes (only with `load_all=True`) |

Injections differ in size, so by default each experiment is divided by its
injection volume (``normalization='injectionVolume'``). Pass
``normalization='none'`` to keep the raw values.

## Step 2: Plot the projections on slices

Plot the average projection density in the caudate putamen (CP), on 10 evenly
spaced coronal slices:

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

All of these options have defaults, so ``proj.plot('CP')`` gives the same
figure. Each panel is one slice through CP; darker means a stronger projection.
Use ``plane='sagittal'`` for a sagittal view.

## Step 3: See it in 3D

Show the injection sites together with the target region, drawn as a
transparent volume:

```python
proj.plot_3d('CP', animate=True)
```

In a Jupyter notebook you get a rotating animation. Set ``animate=False`` for a
still figure.

## Step 4: Keep only the strong projections

To see where the projection is strongest, apply a threshold. Here, the top 10%
of voxels:

```python
proj.threshold('CP', 90, method='percentile')
```

The threshold can also be a raw density (``'absolute'``), a z-score
(``'zscore'``) or a fraction of the maximum (``'relative'``).

## Step 5: Compare source regions

Give each source region a group number, and you get one row of slices per
group:

```python
grouped = bsv.load(
    source=['VISp', 'VISl', 'VISal', 'VISam', 'VISpl', 'VISpm'],
    groups=[1,      2,      2,       3,       3,       3])

grouped.plot('CP')
```

For one row per source region, use ``separate=True`` instead of ``groups``.

## In MATLAB

Brain Street View needs MATLAB 2019a or later. To install it,
[clone](https://docs.github.com/en/repositories/creating-and-managing-repositories/cloning-a-repository)
the [repository](https://github.com/Julie-Fabre/brain_street_view) and the
packages below, then add all of their folders to
[MATLAB's path](https://mathworks.com/help/matlab/ref/pathtool.html):

- [allenCCF](https://github.com/cortex-lab/allenCCF), for the Allen atlas files
  (the annotation volumes are on
  [figshare](https://figshare.com/articles/dataset/Modified_Allen_CCF_2017_for_cortex-lab_allenCCF/25365829))
- [npy-matlab](https://github.com/kwikteam/npy-matlab), to read `.npy` files
- [brewermap](https://github.com/DrosteEffect/BrewerMap), for colormaps
- [prettify-matlab](https://github.com/Julie-Fabre/prettify_matlab), for figure styling
- [YAHT](https://github.com/Julie-Fabre/YAHT), for the brain surface in the 3D plot

The steps are then the same as in Python. Here the folders are remembered
between sessions:

```matlab
bsv.setPaths('Atlas', '/path/to/allenCCF', 'Cache', '/path/to/cache');

proj = bsv.load({'VISp', 'VISl'});
bsv.plot(proj, 'CP')
bsv.plot3D(proj, 'CP')
bsv.threshold(proj, 'CP', 90)

grouped = bsv.load({'VISp', 'VISl', 'VISal'}, 'Groups', [1, 2, 2]);
bsv.plot(grouped, 'CP')
```

## Where to go next

- {doc}`gene_expression`: where genes are expressed, from the Allen ISH data
- {doc}`interactive_viewer`: scroll through the brain, several source regions at once
- {doc}`striatum_analysis`: projection strength per striatal subregion
- {doc}`examples`: how published studies have used Brain Street View
- {doc}`api`: every function, including the lower-level ones that `bsv.load`
  and `proj.plot` call for you
