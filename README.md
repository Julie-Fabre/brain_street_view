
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

**Python** (3.10–3.12)
```bash
pip install brain-street-view
```

```python
import bsv

bsv.set_paths(atlas='/path/to/allenCCF', cache='/path/to/cache')

proj = bsv.load(source=['VISp', 'VISl'])       # find experiments + fetch data
proj.plot('CP')                                # 2D slices through the striatum
proj.plot_3d('CP')                             # injection sites + target region in 3D
proj.threshold('CP', 90)                       # keep the top 10% of pixels

# one row per source region
bsv.load(source=['VISp', 'VISl', 'VISam'], separate=True).plot('CP')

# gene expression (Allen ISH)
expr = bsv.load_expression(['Drd1', 'Drd2'])
expr.plot('CP')                                # expression on the same slices, one row per gene
expr.plot_sections('CP')                       # the tissue sections at full resolution
expr.plot_interactive('CP')                    # scroll through the brain (Jupyter)
```

**MATLAB** (2019a or later)
```matlab
bsv.setPaths('Atlas', '/path/to/allenCCF', 'Cache', '/path/to/cache');

proj = bsv.load({'VISp', 'VISl'});             % find experiments + fetch data
bsv.plot(proj, 'CP')                           % 2D slices through the striatum
bsv.plot3D(proj, 'CP')                         % injection sites + target region in 3D
bsv.threshold(proj, 'CP', 90)                  % keep the top 10% of pixels

% gene expression (Allen ISH)
bsv.plotExpression(bsv.loadExpression({'Drd1', 'Drd2'}), 'CP')
```

<p align="center">
  <img src="./images/docs/plot_separate_cortex_CP.png" width="100%" alt="Projections to the caudate putamen from four cortical areas, one row per source region, on six coronal slices">
</p>

The first run downloads data from the Allen API and the Allen CCF atlas files (~2.4 GB), and caches both; later runs load from disk. For full examples, see `example.ipynb` (Python) and `gettingStarted.mlx` (MATLAB).

### 📖 Documentation

Everything else is in the **[documentation](https://brain-street-view.readthedocs.io/en/latest/)**:

- [Getting started](https://brain-street-view.readthedocs.io/en/latest/getting_started.html): installation and a first figure, step by step
- [Find and fetch](https://brain-street-view.readthedocs.io/en/latest/find_and_fetch.html): choosing experiments, grouping by injection location, and the step-by-step functions with every option
- Plotting: [2D slices](https://brain-street-view.readthedocs.io/en/latest/plot_2d.html), [3D](https://brain-street-view.readthedocs.io/en/latest/plot_3d.html), [injection sites](https://brain-street-view.readthedocs.io/en/latest/plot_injections.html), [interactive viewer](https://brain-street-view.readthedocs.io/en/latest/interactive_viewer.html)
- [Comparing regions](https://brain-street-view.readthedocs.io/en/latest/compare_regions.html) and [thresholding](https://brain-street-view.readthedocs.io/en/latest/thresholding.html)
- [Gene expression](https://brain-street-view.readthedocs.io/en/latest/gene_expression.html): Allen ISH data, and how accurately tissue sections line up with the atlas
- [Examples from published work](https://brain-street-view.readthedocs.io/en/latest/examples.html) and the [API reference](https://brain-street-view.readthedocs.io/en/latest/api.html)

### ⚒️ Installation notes

- **Python, from source**: clone the repository and run `pip install -e .`. We recommend a fresh conda or `venv` environment.
- **Section alignment (optional)**: `pip install itk-elastix` lets Brain Street View line up ISH tissue sections with the atlas more accurately than the Allen Institute's own alignment. Everything works without it, with less precise outlines.
- **MATLAB**: clone this repository and the dependencies below, and add them to MATLAB's path.
  - [allenCCF](https://github.com/cortex-lab/allenCCF) (atlas files, with the annotation volumes on [figshare](https://figshare.com/articles/dataset/Modified_Allen_CCF_2017_for_cortex-lab_allenCCF/25365829))
  - [npy-matlab](https://github.com/kwikteam/npy-matlab)
  - [brewermap](https://github.com/DrosteEffect/BrewerMap)
  - [prettify-matlab](https://github.com/Julie-Fabre/prettify_matlab)
  - [YAHT](https://github.com/Julie-Fabre/YAHT) (brain surface in the 3D plot)

### 📬 Contact me
If you run into any issues or if you have any suggestions, please raise a github issue, create a pull request or email me: [juliemfabre[at]gmail[dot]com](mailto:juliemfabre@gmail.com).
