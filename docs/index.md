# Brain Street View

Brain Street View lets you look at where brain regions project to, using the [Allen Mouse Brain Connectivity Atlas](http://connectivity.brain-map.org/) ([Oh et al., Nature, 2014](https://doi.org/10.1038/nature13186)). You name the regions; it finds the tracing experiments, downloads them, and plots the projections on atlas slices or in 3D. It can also show where genes are expressed, from the Allen in situ hybridization data ([Lein et al., Nature, 2007](https://doi.org/10.1038/nature05453)).

It works in both **Python** and **MATLAB**.

📦 **Source code:** [github.com/Julie-Fabre/brain_street_view](https://github.com/Julie-Fabre/brain_street_view)

```{image} ../images/bsv.png
:width: 200px
:align: center
```

## Installation

**Python** (3.10–3.12). We recommend a fresh conda environment:

```bash
conda create -n bsv python=3.11
conda activate bsv
pip install brain-street-view
```

A `venv` works just as well, and plain `pip install brain-street-view` is fine if you
don't want a separate environment.

To install from source instead:

```bash
conda create -n bsv python=3.11
conda activate bsv
git clone https://github.com/Julie-Fabre/brain_street_view.git
cd brain_street_view
pip install -e .
```

**MATLAB** (2019a or later). Clone the [repository](https://github.com/Julie-Fabre/brain_street_view) and add it to [MATLAB's path](https://uk.mathworks.com/help/matlab/ref/pathtool.html). You also need [npy-matlab](https://github.com/kwikteam/npy-matlab), [brewermap](https://github.com/DrosteEffect/BrewerMap), [prettify-matlab](https://github.com/Julie-Fabre/prettify_matlab) and, for the 3D plot, [YAHT](https://github.com/Julie-Fabre/YAHT).

**The atlas.** The Allen CCF atlas files (~2.4 GB) are downloaded for you the first time you make a plot, into the atlas folder you set with `bsv.set_paths`. If you prefer, you can download them yourself from [figshare](https://figshare.com/articles/dataset/Modified_Allen_CCF_2017_for_cortex-lab_allenCCF/25365829).

## Quick start

```python
import bsv

bsv.set_paths(atlas='/path/to/allenCCF', cache='/path/to/cache')
proj = bsv.load(source=['VISp', 'VISl'])   # find experiments + download projection data
proj.plot('CP')                            # 2D slices through the striatum
```

The first run downloads the data and the atlas; after that everything loads from
your cache folder. {doc}`getting_started` walks through the rest.

```{toctree}
:maxdepth: 1
:caption: Contents

getting_started
find_and_fetch
plot_2d
plot_3d
plot_injections
interactive_viewer
compare_regions
thresholding
gene_expression
striatum_analysis
examples
api
contributing
```
