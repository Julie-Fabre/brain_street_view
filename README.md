
# Brain Street View <img src="./images/bsv.png" width="20%" title="bsv" alt="bsv" align="left" vspace = "20">

[![PyPI version](https://img.shields.io/pypi/v/brain-street-view.svg)](https://pypi.org/project/brain-street-view/)
[![Tests](https://github.com/Julie-Fabre/brain_street_view/actions/workflows/tests.yml/badge.svg)](https://github.com/Julie-Fabre/brain_street_view/actions/workflows/tests.yml)
[![Documentation](https://readthedocs.org/projects/brain-street-view/badge/?version=latest)](https://brain-street-view.readthedocs.io/en/latest/?badge=latest)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/downloads/)
[![MATLAB 2019a+](https://img.shields.io/badge/MATLAB-2019a%2B-orange.svg)](https://mathworks.com/products/matlab.html)

Load and plot Allen Connectivity Data ([Oh et al., Nature, 2014](https://doi.org/10.1038/nature13186)) and Allen in situ hybridization (ISH) gene expression data ([Lein et al., Nature, 2007](https://doi.org/10.1038/nature05453))

Available in both **MATLAB** and **Python**. **[Documentation](https://brain-street-view.readthedocs.io)**

<p align="center">
  <img src="./images/docs/upstream_projectome_scroll.gif" width="80%" alt="Scrolling through coronal slices showing projections into the caudate putamen from visual (VISam) and somatosensory (SSp-m) cortex, each in its own colour">
</p>

*Scroll through the brain to see projections into a target region from several source areas at once, each in its own colour ([interactive slice viewer](https://brain-street-view.readthedocs.io/en/latest/interactive_viewer.html)).*

<p align="center">
  <img src="./images/docs/expression_signal_scroll.gif" width="80%" alt="Scrolling front to back through the brain, showing where three genes are expressed (Prox1, Rgs9, Slc17a6), each in its own colour on the atlas outlines, from Allen ISH tissue sections">
</p>

*Scroll through the brain to see where genes are expressed (Allen ISH), each gene in its own colour ([gene expression](https://brain-street-view.readthedocs.io/en/latest/gene_expression.html)).*

<p align="center">
  <img src="./images/docs/expression_tissue_scroll.gif" width="100%" alt="Scrolling front to back through the Allen ISH tissue sections of three genes (Prox1, Rgs9, Slc17a6) side by side, warped into the atlas frame, with atlas boundaries drawn on the tissue and the dentate gyrus granule layer and caudate putamen outlined in colour">
</p>

*Or look at the stained tissue itself, one panel per gene, with the atlas drawn on top (`view='ish'`).*

### 🏁 Quick start

**Python**:
```bash
pip install brain-street-view
```
Then open `example.ipynb` or run `example.py`. The first run downloads images from the Allen API and caches them locally. Subsequent runs load from cache.

**MATLAB**:
See the script `gettingStarted.mlx`. Requires MATLAB>=2019a.

### ⚒️ Installation

#### Python

Brain Street View supports Python 3.10–3.12. We recommend installing into a fresh
conda environment to avoid dependency conflicts:

```bash
conda create -n bsv python=3.11
conda activate bsv
pip install brain-street-view
```

(A `venv` works just as well: `python -m venv bsv && source bsv/bin/activate`.)
If you prefer not to use an environment, `pip install brain-street-view` on its own
is fine too.

Or from source:
```bash
conda create -n bsv python=3.11
conda activate bsv
git clone https://github.com/Julie-Fabre/brain_street_view.git
cd brain_street_view
pip install -e .
```

Optional, for gene expression: `pip install itk-elastix` lets Brain Street View line up the ISH tissue sections with the atlas more accurately than the Allen Institute's own alignment. Everything works without it, with less precise outlines. Either way the outlines are approximate; the [gene expression docs](https://brain-street-view.readthedocs.io/en/latest/gene_expression.html) say how accurate to expect them to be.

The Allen CCF atlas files (~2.4 GB) are downloaded automatically the first time a plotting function is called. They are saved to the `allen_atlas_path` you specify. You can also download them manually from [figshare](https://figshare.com/articles/dataset/Modified_Allen_CCF_2017_for_cortex-lab_allenCCF/25365829) and place them in your `allen_atlas_path`.

#### MATLAB

- [Clone](https://docs.github.com/en/repositories/creating-and-managing-repositories/cloning-a-repository) the [repository](https://github.com/Julie-Fabre/brain_street_view) and the dependencies below.
- Add BrainStreetView's and the dependencies' folders to [MATLAB's path](https://uk.mathworks.com/help/matlab/ref/pathtool.html).

MATLAB dependencies:
- [allenCCF](https://github.com/cortex-lab/allenCCF), to get Allen Atlas files (annotation volumes on [figshare](https://figshare.com/articles/dataset/Modified_Allen_CCF_2017_for_cortex-lab_allenCCF/25365829))
- [npy-matlab](https://github.com/kwikteam/npy-matlab), to read in .npy files
- [brewermap](https://github.com/DrosteEffect/BrewerMap), to generate colormaps
- [prettify-matlab](https://github.com/Julie-Fabre/prettify_matlab), to make plots pretty.
- [YAHT](https://github.com/Julie-Fabre/YAHT), for the brain surface in the 3D plot (`plotConnectivity3D` / `plot3D`).

### 📖 Usage

#### Short version

Set your folders once, load the data once, then plot from the result. It
remembers the atlas, the normalization and the region grouping for you.

**Python**
```python
import bsv

bsv.set_paths(atlas='/path/to/allenCCF', cache='/path/to/cache')  # or env vars BSV_ATLAS_PATH / BSV_CACHE_PATH

proj = bsv.load(source=['VISp', 'VISl'])       # find experiments + fetch data
proj.plot('CP')                                # 2D slices through the striatum
proj.plot('CP', plane='sagittal', slices=6)
proj.plot_3d('CP')                             # injection sites + target region in 3D
proj.threshold('CP', 90)                       # keep the top 10% of pixels

# one row per source region (or groups=[1, 1, 2] to pool regions)
bsv.load(source=['VISp', 'VISl', 'VISam'], separate=True).plot('CP')

# gene expression (Allen ISH)
expr = bsv.load_expression(['Drd1', 'Drd2'])
expr.plot('CP')                                # 200 um expression grid on the same slices, one row per gene
expr.plot_sections('CP')                       # the ISH tissue sections at full resolution, region outlined
expr.plot_interactive('CP')                    # scroll through the brain, one colour per gene (Jupyter)
expr.plot_interactive('CP', view='ish')        # same, showing the stained tissue itself, one panel per gene
```

**MATLAB**
```matlab
bsv.setPaths('Atlas', '/path/to/allenCCF', 'Cache', '/path/to/cache'); % remembered across sessions

proj = bsv.load({'VISp', 'VISl'});             % find experiments + fetch data
bsv.plot(proj, 'CP')                           % 2D slices through the striatum
bsv.plot(proj, 'CP', 'Plane', 'sagittal', 'Slices', 6)
bsv.plot3D(proj, 'CP')                         % injection sites + target region in 3D
bsv.threshold(proj, 'CP', 90)                  % keep the top 10% of pixels

% one row per source region (or 'Groups', [1 1 2] to pool regions)
bsv.plot(bsv.load({'VISp', 'VISl', 'VISam'}, 'Separate', true), 'CP')

% gene expression (Allen ISH) on the same slices, one row per gene
bsv.plotExpression(bsv.loadExpression({'Drd1', 'Drd2'}), 'CP')
```

The step-by-step functions below give access to every option and are what the
short version calls underneath.

#### Python
```python
import bsv

# 1. Find experiments by injected region (source search)
# Checkout region acronyms here: https://connectivity.brain-map.org/
experiment_ids = bsv.find_connectivity_experiments(
    regions=['VISp', 'VISl'])       # list of injection region acronyms to search for

# 2. Fetch fluorescence data
(imgs,                       # ndarray (AP x DV x ML x groups): averaged projection fluorescence volumes
 inj_summary,               # dict of lists: injection metadata per experiment (coordinates, volumes, etc.)
 individual_projections,    # ndarray or None: per-experiment volumes (only populated if load_all=True)
 experiment_region_info     # dict: per-experiment region and group metadata
) = bsv.fetch_connectivity_data(
    experiment_ids=experiment_ids,
    save_location='/path/to/cache', # local directory for caching downloaded data
    file_name='',                   # base name for the cached metadata CSV ('' to skip)
    normalization_method='injectionIntensity',  # 'none' or 'injectionIntensity' (divide by injection volume)
    subtract_other_hemisphere=False,            # subtract contralateral hemisphere signal
    allen_atlas_path='/path/to/allenCCF')       # path to the Allen CCF atlas directory

# 3. Plot projections to striatum
bsv.plot_connectivity(
    experiment_data=imgs,
    allen_atlas_path='/path/to/allenCCF',  # path to the Allen CCF atlas directory
    output_region='CP',                    # target region acronym to visualize
    number_of_chunks=10,                   # number of evenly spaced slices to display
    number_of_pixels=15,                   # number of 2D histogram bins per axis per slice (bin size adapts to region extent)
    plane='coronal',                       # 'coronal' or 'sagittal'
    region_only=True,                      # mask display to target region boundary
    smoothing=2,                           # Gaussian smoothing sigma in pixels (0 for none)
    color_limits='global',                 # 'global', 'per_slice', or [min, max]
    color=None,                            # RGB colour(s) for region groups, or None for default
    normalization_info='injectionIntensity')

# 4. 3D visualization
bsv.plot_connectivity_3d(
    injection_summary=inj_summary,
    allen_atlas_path='/path/to/allenCCF',  # path to the Allen CCF atlas directory
    region_to_plot='CP',                   # target region acronym
    plot_patch=True)                       # render region as solid isosurface (False for grid)
```

See `example.ipynb` for the full workflow including region grouping, thresholding, and CP subregion analysis.

#### MATLAB
```matlab
% 1. Find experiments
experimentIDs = bsv.findConnectivityExperiments({'VISp', 'VISl'}); % list of injection region acronyms

% 2. Fetch data
[experimentImgs, ...         % ndarray (AP x DV x ML x groups): averaged projection fluorescence volumes
 injectionSummary, ...      % struct: injection metadata per experiment (coordinates, volumes, etc.)
 individualProjections, ... % ndarray or []: per-experiment volumes (only populated if loadAll=true)
 experimentRegionInfo ...   % struct: per-experiment region and group metadata
] = bsv.fetchConnectivityData( ...
    experimentIDs, ...      % experiment IDs from findConnectivityExperiments
    saveLocation, ...       % local directory for caching downloaded data
    fileName, ...           % base name for cached metadata CSV ('' to skip)
    'injectionIntensity', ...  % normalization: 'none' or 'injectionIntensity'
    false, ...              % subtract contralateral hemisphere signal
    '', ...                 % grouping method: 'AP', 'ML', 'DV', or '' for none
    allenAtlasPath);        % path to the Allen CCF atlas directory

% 3. Plot
bsv.plotConnectivity( ...
    experimentImgs, ...     % projection density array from fetchConnectivityData
    allenAtlasPath, ...     % path to the Allen CCF atlas directory
    'CP', ...               % target region acronym to visualize
    10, ...                 % number of evenly spaced slices to display
    15, ...                 % number of 2D histogram bins per axis per slice (bin size adapts to region extent)
    'coronal', ...          % plane: 'coronal' or 'sagittal'
    true, ...               % region_only: mask display to target region boundary
    2, ...                  % smoothing: Gaussian sigma in pixels (0 for none)
    'global', ...           % color_limits: 'global', 'per_slice', or [min, max]
    [], ...                 % color: RGB colour(s) for region groups, or [] for default
    'injectionIntensity')   % normalization method used during fetch
```

See `+bsv/example.m` for the full MATLAB workflow.

### 🖼️ Gallery
 - gene expression (Allen ISH): *Prox1* tissue sections through the dentate gyrus at 4 µm per pixel, granule cell layer outlined (`expr.plot_sections('DG-sg')`)
<img src="./images/docs/plot_expression_sections_Prox1_DG.png" width="100%" title="ish_sections_prox1" vspace = "20">

- gene expression (Allen ISH): *Prox1*, *Rgs9* and *Slc17a6* expression from the tissue sections, each in its own colour on the atlas, one frame of the interactive navigator (`expr.plot_interactive()`)
<img src="./images/docs/plot_expression_interactive.png" width="100%" title="ish_navigator" vspace = "20">

- gene expression (Allen ISH): *Drd1* and *Drd2* expression in the striatum, from the 200 µm expression grid (`expr.plot('CP')`)
<img src="./images/docs/plot_expression_CP.png" width="100%" title="ish_cp" vspace = "20">

 - projections from visual cortices to striatum: injection sites and striatum plotted in 3D
<img src="./images/visualInjections.gif" width="50%" title="ex_vis_cp" vspace = "20">

- example injections in primary visual cortex (VISp)
<img src="./images/ex_VISp.png" width="100%" title="ex_visp" vspace = "20">

- example injections in antero-lateral visual cortex (VISal)
<img src="./images/ex_VISal.png" width="100%" title="ex_visal" vspace = "20">

- projections from visual cortices (VIS) to striatum (CP)
<img src="./images/ex_VIS_to_CP.png" width="100%" title="ex_vis_cp" vspace = "20">


### 📬 Contact me
If you run into any issues or if you have any suggestions, please raise a github issue, create a pull request or email me: [juliemfabre[at]gmail[dot]com](mailto:juliemfabre@gmail.com).
