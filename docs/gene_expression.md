# Gene expression (ISH)

The [Allen Mouse Brain Atlas](https://mouse.brain-map.org/) has in situ
hybridization (ISH) data for about 20,000 genes
([Lein et al., Nature, 2007](https://doi.org/10.1038/nature05453)). Brain Street
View can load it next to the projection data, so you can look at where a gene is
expressed in the region you are studying.

There are four ways to look at a gene, from coarse to fine:

| | What you see | Function |
|---|---|---|
| [Expression in a region](#expression-in-a-region) | The 3D expression grid, masked to a region, on the same slices as the projection plots | `expr.plot` |
| [Slices of the grid](#slices-of-the-expression-grid) | The same grid, not masked, with regions outlined | `expr.plot_slices` |
| [Tissue sections](#tissue-sections) | The ISH sections themselves, at up to 1 µm per pixel | `expr.plot_sections` |
| [Scrolling through the brain](#scrolling-through-the-brain) | Every section in turn, one colour per gene | `expr.plot_interactive` |

Everything starts with `bsv.load_expression`, which takes one or more gene
symbols as written on [mouse.brain-map.org](https://mouse.brain-map.org/).

## Expression in a region

```{image} ../images/docs/plot_expression_CP.png
:width: 100%
```
*Drd1, Drd2 and Rorb in the caudate putamen (CP), across 8 evenly spaced coronal slices. Each row is scaled to its own maximum.*

**Python:**
```python
expr = bsv.load_expression(
    ['Drd1', 'Drd2', 'Rorb'],   # gene symbols, as on mouse.brain-map.org
    plane=None,                 # 'coronal' / 'sagittal' to use only those ISH experiments
    metric='energy',            # 'energy' (default), 'density' or 'intensity'
    outlines='2011')            # region outlines: '2011' atlas (matches the ISH data) or 'ccfv3'

(expr_array,    # ndarray (n_bins x n_bins x genes x n_slices): binned expression per slice
 expr_coords    # list of bin edge arrays: spatial coordinates of each slice panel
) = expr.plot(
    'CP',                     # target region acronym to visualize
    slices=8,                 # same options as proj.plot
    normalize_by_gene=True)   # scale each gene (row) to its own maximum
```

**MATLAB:**
```matlab
expr = bsv.loadExpression( ...
    {'Drd1', 'Drd2', 'Rorb'}, ...   % gene symbols, as on mouse.brain-map.org
    'Plane', '', ...                % 'coronal' / 'sagittal' to use only those ISH experiments
    'Metric', 'energy', ...         % 'energy' (default), 'density' or 'intensity'
    'Outlines', '2011');            % region outlines: '2011' atlas (matches the ISH data) or 'ccfv3'

[exprArray, ...   % binned expression per slice
 exprCoords ...   % cell array of bin edge arrays: spatial coordinates of each slice panel
] = bsv.plotExpression(expr, ...
    'CP', ...                      % target region acronym to visualize
    'Slices', 8, ...               % same options as bsv.plot
    'NormalizeByGene', true);      % scale each gene (row) to its own maximum
```

`expr.plot` takes the same options as `proj.plot`, and gives one row per gene.

The data behind it is in `expr.data`: an AP x DV x ML x genes array on the same
100 µm grid as `proj.data`, so you can compare expression and projection
density voxel by voxel. `expr.experiments` lists the ISH experiments that were
averaged for each gene.

## Slices of the expression grid

`plot_slices` shows whole coronal slices of the grid instead of masking it to
one region. The slices span the regions you name, front to back, and each
region is outlined. Use `margin` to zoom in; leave it out to see the whole
hemisphere.

```{image} ../images/docs/plot_expression_slices_Prox1_DG.png
:width: 100%
```
*Prox1 around the dentate gyrus (DG). Each square is one 200 µm voxel of the Allen expression grid.*

**Python:**
```python
expr = bsv.load_expression('Prox1')
expr.plot_slices('DG',             # region(s) to span and outline
                 slices=6,         # number of evenly spaced coronal slices
                 margin=500,       # zoom: µm kept around the regions (None for the whole hemisphere)
                 smoothing=0)      # Gaussian sigma in 100 µm voxels (0 for none)
```

**MATLAB:**
```matlab
expr = bsv.loadExpression('Prox1');
bsv.plotExpressionSlices(expr, 'DG', ...   % region(s) to span and outline
    'Slices', 6, ...                       % number of evenly spaced coronal slices
    'Margin', 500, ...                     % zoom: µm kept around the regions ([] for the whole hemisphere)
    'Smoothing', 0);                       % Gaussian sigma in 100 µm voxels (0 for none)
```

## Tissue sections

The expression grid is coarse: 200 µm voxels. If you want to see individual
cells, `plot_sections` shows the tissue sections the grid was computed from.
They were imaged at about 1 µm per pixel, one section every 200 µm.

```{image} ../images/docs/plot_expression_sections_Prox1_DG.png
:width: 100%
```
*Prox1 sections through the dentate gyrus, front to back, at 4 µm per pixel. Prox1 labels the granule cell layer, outlined here (`DG-sg`).*

**Python** (not yet available in MATLAB):
```python
expr = bsv.load_expression('Prox1')
sections = expr.plot_sections(
    'DG-sg',         # region(s) to show and outline: here the granule cell layer of the dentate gyrus
    slices=6,        # maximum number of sections, spread over those crossing the region
    margin=500,      # µm of tissue shown around the region
    resolution=4,    # target µm per pixel (about 1, 2, 4, 8, ... are available)
    view='ish',      # 'ish' for the stained tissue, 'expression' for the Allen expression mask
    align=True)      # line the outlines up with the tissue (needs itk-elastix; see below)
```

One experiment is shown per gene, a coronal one when there is one. `sections`
tells you which images were shown and where they come from (image id, section
number, AP position, µm per pixel).

Two practical points:

- **Pick the outline that matches the gene.** A region acronym includes its
  sub-structures. `'DG'` is the whole dentate gyrus; Prox1 labels only its
  granule cell layer, `'DG-sg'`, which is less than a quarter of it.
- **The outlines are approximate.** They are drawn where the atlas says the
  region is, and a section never matches the atlas perfectly. See
  [how accurate the outlines are](#how-accurate-are-the-outlines).

## Scrolling through the brain

`expr.plot_interactive` opens a slider in Jupyter that takes you through the
brain from front to back, one section at a time. Each gene has its own colour,
drawn on the atlas outlines.

```{image} ../images/docs/expression_signal_scroll.gif
:width: 100%
```
*Prox1 (dentate gyrus), Rgs9 (striatum) and Slc17a6 (thalamus and other glutamatergic nuclei).*

**Python** (not yet available in MATLAB):
```python
expr = bsv.load_expression(['Prox1', 'Rgs9', 'Slc17a6'], plane='coronal')
expr.plot_interactive(
    None,              # region(s) to mark (optional): shaded in grey and outlined
    resolution=16,     # µm per pixel
    view='signal',     # 'signal': detected expression, one colour per gene, all genes in one panel
                       # 'ish': the stained tissue itself, one panel per gene, atlas drawn on top
                       # 'expression': the Allen expression mask, one panel per gene
    align=True,        # line the sections up with the atlas (needs itk-elastix)
    boundaries=True,   # draw the boundaries of all atlas structures
    warp=True)         # reshape sections to fit the atlas; False ('ish', 'expression') shows them as imaged
```

The colours show where the Allen Institute detected labelled cells in each
section, and how strongly. This comes straight from the section images, at
their own resolution and without smoothing, so it is much finer than the
200 µm grid.

If you would rather see the tissue itself, use `view='ish'`. You then get one
panel per gene, with the atlas drawn on top and the regions you name outlined
in colour:

```{image} ../images/docs/expression_tissue_scroll.gif
:width: 100%
```
*The same three genes with `expr.plot_interactive(['DG-sg', 'CP'], view='ish')`. The dentate gyrus granule layer and the caudate putamen are outlined.*

You can also save a single section as a figure, or the whole scroll as an
animation:

```python
expr.plot_interactive(static_ap=70, save_path='ish_level70.png')   # the section nearest ARA level 70 (7 mm)
expr.plot_interactive(save_gif='ish_scroll.gif')                   # all sections, as a GIF
```

A few things to know when reading these views:

- **It is for browsing, not measuring.** Each section is reshaped to fit the
  atlas, which is what keeps the view still while you scroll and lets several
  genes share one drawing. Where that fit is off, the signal is off by the same
  amount ([see below](#how-accurate-are-the-outlines)).
- **Genes come from different brains.** Each gene is one experiment, and its
  sections do not fall at exactly the same levels as another gene's. The slider
  follows the first gene; the others show their nearest section, up to 100 µm
  away. The atlas is drawn for the first gene's section.
- **The outlines are smoothed for display**, so they can differ from the atlas
  by about one voxel (25 µm).
- **The first pass is slow.** A section is lined up with the atlas the first
  time you see it, which takes a few seconds. After that it is cached.

## How accurate are the outlines?

Short answer: with the alignment step on, usually within 50–100 µm of where
they should be, and occasionally a few hundred µm off. Good enough to say which
structure a group of cells belongs to; not good enough to assign a single cell
at a border.

### Why an alignment step is needed

The Allen Institute placed each experiment in the atlas by stacking its
sections into a volume and fitting that volume to the atlas with a simple
(linear) transform. That leaves two kinds of error:

- the whole series can sit at the wrong level or angle. In some experiments
  sections are 500 µm or more from their true front-back position;
- within a section, structures are typically 100–200 µm from their outline,
  because every section is stretched a little differently when it is mounted.

With `align=True` (the default), `plot_sections` and `plot_interactive` correct
both, using [elastix](https://elastix.dev):

1. **The whole series, in 3D.** The stacked sections are registered to the
   Nissl volume of the Allen Reference Atlas. This fixes the level and cutting
   angle, using all the sections of the experiment together.
2. **Each section, in its own plane.** The section is then registered to the
   atlas plane it corresponds to, which takes care of local stretching.

Only the look of the tissue is used for this, never the gene's expression
pattern or the region you asked for. That is what makes it work the same way
for any gene.

This needs elastix, which is an optional install:

```bash
pip install itk-elastix
```

Without it you get a warning, and the outlines are drawn with the Allen
alignment. You can also ask for that yourself with `align=False`.

Everything is cached. The first time you use an experiment, a low-resolution
copy of all its sections is downloaded for the 3D step (about a minute), and
the atlas Nissl volume is downloaded once to your atlas folder (136 MB).

### How well it works

We checked this on marker genes: genes whose labelled cells sit in one
well-defined structure, so the distance between the cells and the atlas outline
tells you how good the alignment is. The numbers below are how far the outline
would have to move to sit on the labelled cells (median over sections).

| Gene and structure | Sections | Allen alignment | With `align=True` |
|---|---|---|---|
| Prox1, dentate gyrus granule layer (coronal) | 8 | 145 µm | 17 µm |
| Prox1, dentate gyrus granule layer (sagittal) | 8 | 186 µm | 24 µm |
| Gpr151, medial habenula | 7 | 102 µm | 38 µm |
| Tac2, medial habenula | 8 | 130 µm | 67 µm |
| Rgs9, striatum | 8 | 212 µm | 71 µm |
| Pvalb, reticular thalamic nucleus | 8 | 170 µm | 76 µm |
| Tph2, dorsal raphe | 8 | 252 µm | 105 µm |
| Th, substantia nigra compacta and VTA | 5 | 272 µm | 140 µm |
| **All 60 sections** | | **171 µm** | **56 µm** |

The 3D step matters most for small nuclei in experiments that were placed at
the wrong level. Here is the share of labelled cells that end up within 100 µm
of their structure, counted over all the sections of an experiment:

| Gene and structure (experiment) | Allen alignment | With `align=True` |
|---|---|---|
| Dbh, locus coeruleus (326) | 8 % | 50 % |
| Dbh, locus coeruleus (79907893) | 13 % | 67 % |
| Th, substantia nigra compacta and VTA (1056) | 39 % | 66 % |
| Th, locus coeruleus (1056) | 4 % | 30 % |
| Tph2, dorsal raphe | 37 % | 41 % |
| Calca, parabrachial nucleus | 35 % | 36 % |

Th and Calca are also expressed in cell groups next to these nuclei, so they
can never reach 100 % here, whatever the alignment.

### Limitations

- **Expect 50–100 µm, sometimes more.** The typical error is about 60 µm, and
  single sections can still be 100–300 µm off.
- **Now and then it makes things worse.** About one section in seven ended up
  further from the labelled cells than with the Allen alignment. We found no
  reliable way to tell which ones in advance, so they are not flagged. If the
  exact position of a small nucleus matters to you, compare with `align=False`.
- **The brainstem is the hardest area.** The tissue there has few sharp
  landmarks and is often torn. Nuclei such as the locus coeruleus and the
  parabrachial nucleus do improve, but less reliably than structures in the
  hippocampus, habenula, thalamus or striatum.
- **Level and cutting angle are estimates.** The 3D step can move a series by
  several hundred µm and tilt it, so one section may cross a range of
  front-back levels. The marker genes support these corrections, but we have no
  independent measurement of the true angle. This is also why the level printed
  above a panel is an average for that panel.
- **Faint genes are harder.** ISH tissue is compared with a Nissl-stained
  atlas, which are two different stains. A gene with little background staining
  gives the alignment less to work with.
- **The check itself is approximate.** Labelled cells never fill their atlas
  outline exactly, and every brain differs a little from the atlas brain. This
  kind of test cannot resolve differences of 10–20 µm.
- **Only the section views are aligned.** The 200 µm grid (`expr.data`, `plot`,
  `plot_slices`) is computed by the Allen Institute with their own alignment,
  and used as provided.

We also tried four refinements that made no measurable difference, and left
them out: ignoring torn tissue, an extra local alignment around the plotted
region, falling back to the Allen alignment for doubtful sections, and aligning
through the Nissl-stained sections cut from the same brain (which exist for the
more recent experiments).

## Good to know about the data

- **Resolution.** The Allen expression grids have 200 µm voxels. They are put
  on the 100 µm projection grid by repeating each voxel, with no interpolation.
- **Coverage.** Sagittal ISH series exist for about 20,000 genes and cover one
  hemisphere. Coronal series cover both hemispheres but exist for only about
  4,000 genes. All the experiments available for a gene are averaged, skipping
  voxels with no data (`NaN` in `expr.data`), and plots average the two
  hemispheres.
- **Which atlas.** The ISH data are **not** registered to CCFv3, the atlas the
  projection data use. They share its coordinate frame, but were aligned to the
  earlier 2011 Allen Reference Atlas, which was drawn from Nissl sections.
  Expression plots therefore take their outlines from the 2011 atlas by
  default, so that outlines match the data. It is downloaded to your atlas
  folder the first time it is needed (5 MB download, about 150 MB on disk).
- **Comparing with projections.** There is no overall shift between the two
  atlases, but region borders differ by 100–300 µm, about one voxel of the
  expression grid, and regions that were redrawn in CCFv3 differ more (primary
  motor cortex the most, with its centre about 500 µm away). Keep this in mind
  when you compare `expr.data` with `proj.data` voxel by voxel. To draw
  expression with the same CCFv3 outlines as the projection plots, load with
  `outlines='ccfv3'` (`'Outlines', 'ccfv3'` in MATLAB).
- **Single experiments.** Each ISH experiment is one brain, registered on its
  own. In the grid, a small nucleus can be a few hundred µm off in any one
  experiment, so look at several experiments or genes before reading fine
  position from one.
- **Units.** Expression levels cannot be compared between genes, because each
  probe labels with a different efficiency. This is why each gene is scaled to
  its own maximum by default.

If you prefer to do the steps yourself, the underlying functions are
{func}`bsv.find_expression_experiments` and {func}`bsv.fetch_expression_data`
(`bsv.findExpressionExperiments` and `bsv.fetchExpressionData` in MATLAB); see
the {doc}`api`.
