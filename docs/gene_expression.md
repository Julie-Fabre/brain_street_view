# Gene expression (ISH)

Plot gene expression from the [Allen Mouse Brain Atlas](https://mouse.brain-map.org/)
in situ hybridization data ([Lein et al., Nature, 2007](https://doi.org/10.1038/nature05453))
through a target region, on the same slices as the projection plots.

```{image} ../images/docs/plot_expression_CP.png
:width: 100%
```
*Expression of Drd1, Drd2 and Rorb in caudate putamen (CP), across 8 evenly spaced coronal slices. Each row is scaled to its own maximum.*

**Python:**
```python
expr = bsv.load_expression(
    ['Drd1', 'Drd2', 'Rorb'],   # gene acronyms, as on mouse.brain-map.org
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
    {'Drd1', 'Drd2', 'Rorb'}, ...   % gene acronyms, as on mouse.brain-map.org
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

`expr.data` is an AP x DV x ML x genes array on the same 100 µm grid as `proj.data`,
so expression and projection density can be compared voxel by voxel. `expr.experiments`
lists the ISH experiments that were averaged for each gene.

## Full-resolution sections

The expression grid above is 200 µm voxels. `plot_sections` shows the tissue
sections it was computed from, imaged at about 1 µm per pixel, with the region
outline drawn on each. Sections are
200 µm apart, and one experiment is shown per gene (a coronal one when there is one).

```{image} ../images/docs/plot_expression_sections_Prox1_DG.png
:width: 100%
```
*Prox1 ISH sections through the dentate gyrus, anterior to posterior, at 4 µm per pixel. Prox1 labels the granule cell layer, outlined here (`DG-sg`). Outlines are from the 2011 Allen Reference Atlas, which the ISH data are registered to.*

**Python** (not yet available in MATLAB):
```python
expr = bsv.load_expression('Prox1')
sections = expr.plot_sections(
    'DG-sg',         # region(s) to show and outline: here the granule cell layer of the dentate gyrus
    slices=6,        # maximum number of sections, spread over those crossing the region
    margin=500,      # µm of tissue shown around the region
    resolution=4,    # target µm per pixel (about 1, 2, 4, 8, ... are available)
    view='ish',      # 'ish' for the stained tissue, 'expression' for the Allen expression mask
    align=True)      # refine the Allen alignment from the tissue (needs itk-elastix; see below)
```

`sections` holds, for each gene, the images shown and where they come from
(section image id, section number, AP position, µm per pixel).

### Alignment of sections to the atlas

The Allen Institute stacked the sections of each experiment into a volume and
placed it in the atlas with linear (affine) transforms. Two kinds of error
remain: the whole series can sit at the wrong level or angle (in some
experiments sections are 500 µm or more from their true front-back position),
and each section is typically 100–200 µm off locally within its own plane. By
default (`align=True`) `plot_sections` corrects both before choosing the
sections and drawing the outlines, using [elastix](https://elastix.dev):

1. **The whole series, in 3D.** The stacked sections of the experiment are
   registered to the **Nissl volume of the 2011 Allen Reference Atlas** (the
   volume the ISH data were registered to): an affine step, then a smooth
   B-spline deformation with control points every 1 mm. This fixes the level
   and the cutting angle of the sections, using all of them together.
2. **Each section, in its plane.** The section is then registered to the
   Nissl plane it corresponds to: an affine step, then a B-spline deformation
   with control points every 300 µm.

Both steps are driven by mutual information, which suits images of two
different stains, and a bending energy penalty keeps the deformation smooth
where the tissue is uniform or torn. Only the appearance of the tissue is used.
The atlas region a gene is expected in is never used, and strong labelling is
capped so it does not drive the result. The same procedure therefore applies to
any ISH experiment, coronal or sagittal.

Results are cached, so each experiment and each section is only registered
once. The first time an experiment is used, a low-resolution copy of all its
sections is downloaded for the 3D step (about a minute), and the Nissl volume
is downloaded to your atlas folder on first use (136 MB download).

This needs elastix, an optional dependency:

```bash
pip install itk-elastix
```

(or `pip install "brain-street-view[align]"`). Without it, `plot_sections`
warns and draws the outlines with the Allen alignment.

How well this works was checked on marker genes whose labelled structure is
outlined in the atlas (the genes were not used to align their own sections).
First in 3D, over all the sections of an experiment: how much of the labelled
signal within 1 mm of the structure falls within 100 µm of it, and the median
distance from that signal to the structure.

| Gene, structure (experiment) | Within 100 µm: Allen | Series only | Series + section | Median distance: Allen | Series + section |
|---|---|---|---|---|---|
| Dbh, locus coeruleus (326) | 8 % | 39 % | 50 % | 382 µm | 94 µm |
| Dbh, locus coeruleus (79907893) | 13 % | 23 % | 67 % | 238 µm | 56 µm |
| Th, locus coeruleus (1056) | 4 % | 29 % | 30 % | 507 µm | 394 µm |
| Th, substantia nigra compacta and VTA (1056) | 39 % | 64 % | 66 % | 148 µm | 35 µm |
| Calca, parabrachial nucleus | 35 % | 38 % | 36 % | 226 µm | 225 µm |
| Tph2, dorsal raphe | 37 % | 38 % | 41 % | 152 µm | 146 µm |
| Tac2, medial habenula | 86 % | 87 % | 91 % | 0 µm | 0 µm |
| Gpr151, medial habenula | 62 % | 64 % | 66 % | 50 µm | 25 µm |
| Pvalb, reticular thalamic nucleus | 55 % | 60 % | 59 % | 75 µm | 35 µm |
| Prox1, dentate gyrus granule layer (coronal) | 84 % | 97 % | 98 % | 25 µm | 0 µm |
| Prox1, dentate gyrus granule layer (sagittal) | 50 % | 61 % | 64 % | 94 µm | 25 µm |
| Rgs9, striatum | 87 % | 95 % | 96 % | 0 µm | 0 µm |

(Th and Calca are also expressed in neighbouring cell groups, which counts
against them here whatever the alignment.)

Second, section by section: the shift that would best bring the outline onto
the labelled cells (median over sections).

| Gene, outlined structure | Sections | Allen alignment | Refined |
|---|---|---|---|
| Prox1, dentate gyrus granule layer (coronal) | 8 | 145 µm | 17 µm |
| Prox1, dentate gyrus granule layer (sagittal) | 8 | 186 µm | 24 µm |
| Tac2, medial habenula | 8 | 130 µm | 67 µm |
| Gpr151, medial habenula | 7 | 102 µm | 38 µm |
| Pvalb, reticular thalamic nucleus | 8 | 170 µm | 76 µm |
| Tph2, dorsal raphe | 8 | 252 µm | 105 µm |
| Rgs9, striatum | 8 | 212 µm | 71 µm |
| Th, substantia nigra compacta and VTA | 5 | 272 µm | 140 µm |

Pooled over these 60 sections the distance goes from 171 to 56 µm.
Independently of any gene, the atlas brain outline also ends up closer to the
edge of the tissue (202 → 105 µm).

### Limitations of the alignment

The refined alignment is an improvement over the Allen alignment, not a
guarantee. Keep the following in mind when reading the outlines:

- **Typical remaining error.** On the marker genes above, the outline still has
  to move by about 60 µm (median) to sit on the labelled cells, against about
  170–200 µm with the Allen alignment. Individual sections can be 100–300 µm
  off. Treat an outline as accurate to roughly 50–100 µm, not to the cell.
- **Some sections get worse.** Roughly one section in ten to one in seven
  scored worse than with the Allen alignment. No measure we tried (gain in
  image similarity, size or stretch of the deformation) predicts which ones, so
  they are not detected or flagged. Compare with `align=False` when the exact
  position of a small nucleus matters.
- **The brainstem is the weakest area.** Tissue there has few sharp landmarks
  and is often torn. Small nuclei such as the locus coeruleus and the
  parabrachial nucleus improve, but less reliably than hippocampus, habenula,
  thalamus or striatum.
- **Level and cutting angle are estimated.** The 3D step can move a series by
  several hundred µm and tilt it (one section then spans a range of
  front-back levels). This is supported by the marker genes but is not checked
  against an independent measurement. Because of the tilt, the level shown
  above each panel is the average over that panel.
- **ISH and Nissl are different stains.** Both steps compare ISH tissue to a
  Nissl atlas. Genes with little background staining leave less to register
  with. The following were tried and gave no measurable gain over the method
  above: restricting the registration to intact tissue, an extra local
  registration around the plotted region, falling back to the Allen alignment
  for low-confidence sections, and registering through the Nissl sections cut
  from the same brain (available for the more recent experiments only).
- **How it was measured.** The numbers above come from marker genes, whose
  labelled cells do not fill their atlas outline exactly, and from one atlas
  brain that every individual brain differs from. Differences of 10–20 µm are
  below what this can resolve.
- **Sections only.** The refined alignment applies to the section view. The
  200 µm expression grid (`expr.data`, `plot`, `plot_slices`) is computed by
  the Allen Institute with their own alignment and is used as provided.
- **Python only, optional dependency.** Without `itk-elastix` the outlines are
  drawn with the Allen alignment (a warning says so). The section view is not
  available in MATLAB yet.

Pass `align=False` to draw outlines with the Allen alignment as is. Also note
that a region acronym includes its sub-structures: `'DG'` is the whole dentate
gyrus, of which the granule cell layer (`'DG-sg'`) that Prox1 labels is under a
quarter by volume, so pick the outline that matches the gene.

## Interactive section navigator

`expr.plot_interactive` opens a slider in Jupyter that moves front to back
through the brain, one tissue section at a time (sections are 200 µm apart).
By default it shows the expression detected in each section, one colour per
gene, on the atlas outlines.

```{image} ../images/docs/expression_signal_scroll.gif
:width: 100%
```
*Scrolling through the expression of Prox1 (dentate gyrus), Rgs9 (striatum) and Slc17a6 (thalamus and other glutamatergic nuclei), from their ISH sections.*

**Python** (not yet available in MATLAB):
```python
expr = bsv.load_expression(['Prox1', 'Rgs9', 'Slc17a6'], plane='coronal')
expr.plot_interactive(
    None,              # region(s) to mark (optional): shaded in grey and outlined
    resolution=16,     # µm per pixel
    view='signal',     # 'signal': detected expression, one colour per gene, all genes in one panel
                       # 'ish': the stained tissue itself, one panel per gene, atlas drawn on top
                       # 'expression': the Allen expression mask, one panel per gene
    align=True,        # refine the alignment as in plot_sections (needs itk-elastix)
    boundaries=True,   # draw the boundaries of all atlas structures
    warp=True)         # resample sections into the atlas frame; False ('ish', 'expression') shows them as imaged
```

What is shown:

- **Signal.** The expression mask the Allen Institute computed for each tissue
  section (where labelled cells were detected, and how strongly), at the
  resolution of the image and without any smoothing. It comes from one
  experiment per gene (a coronal one when there is one), not from the 200 µm
  grid.
- **Atlas frame.** Every section is resampled into the atlas frame with the
  refined alignment, so sections and genes line up and the view stays still as
  you scroll. The atlas outlines are those of the plane of the first gene's
  section; the other genes show their nearest section, which can be up to
  100 µm away.
- **Outlines.** The borders between atlas structures are rounded and softened
  for display, so they can differ from the atlas voxels by about one voxel
  (25 µm).

With `align=True` each section is aligned the first time it is shown (a few
seconds) and then cached; the same
[limitations](#limitations-of-the-alignment) apply. Warping moves the tissue to
the atlas with that alignment, so where the alignment is off the signal is
displaced by the same amount; the view is meant for browsing, not for
measuring.

With `view='ish'` the navigator shows the stained tissue itself instead, one
panel per gene, with the atlas drawn on it and the regions you name outlined in
colour:

```{image} ../images/docs/expression_tissue_scroll.gif
:width: 100%
```
*The same three genes with `expr.plot_interactive(['DG-sg', 'CP'], view='ish')`: the dentate gyrus granule layer and the caudate putamen are outlined.*

For a single section as a static figure pass `static_ap` (an ARA level, in
100 µm units) and optionally `save_path`; for an animation through all sections
pass `save_gif`:

```python
expr.plot_interactive(static_ap=70, save_path='ish_level70.png')
expr.plot_interactive(save_gif='ish_scroll.gif')
expr.plot_interactive(['DG-sg', 'CP'], view='ish')   # the tissue itself, regions outlined in colour
```

## Slices of the expression grid

`plot_slices` shows coronal slices of the 200 µm expression grid that are not
masked to one region. The slices run from the anterior end of the most anterior
region to the posterior end of the most posterior one, with each region
outlined. `margin` zooms in on the regions; without it the whole hemisphere is shown.

```{image} ../images/docs/plot_expression_slices_Prox1_DG.png
:width: 100%
```
*Prox1 in the expression grid around the dentate gyrus (DG). Each square is one 200 µm voxel.*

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

## Things to know about the data


- **Resolution.** The Allen expression grids are 200 µm; they are upsampled
  (nearest neighbour) to the 100 µm projection grid.
- **Coverage.** Coronal ISH series cover both hemispheres but exist for about 4000
  genes; sagittal series exist for about 20000 genes and cover one hemisphere.
  All available experiments for a gene are averaged, ignoring voxels without data
  (`NaN` in `expr.data`), and plots average the two hemispheres.
- **Registration and outlines.** The ISH data are **not** registered to CCFv3.
  They are in the same coordinate frame, but aligned to the earlier (2011,
  Nissl-based) Allen Reference Atlas: Allen's annotation of the expression grid
  is identical, voxel for voxel, to their 2011 annotation. Expression plots
  therefore draw region outlines from the 2011 atlas by default, so outlines
  match the data. It is downloaded to your atlas folder the first time it is
  needed (5 MB download, about 150 MB on disk, at 25 µm).
- **Comparing with projections.** The projection data and their outlines are in
  CCFv3. Between the two atlases there is no systematic offset, but region
  centroids differ by about 100 µm (median) and region borders by 100–300 µm,
  about one voxel of the expression grid. Regions that were redrawn in CCFv3
  differ more (primary motor cortex most, with a centroid about 500 µm away).
  Keep this in mind when comparing `expr.data` with `proj.data` voxel by voxel.
  To draw expression with the same CCFv3 outlines as the projection plots, pass
  `outlines='ccfv3'` (`'Outlines', 'ccfv3'` in MATLAB) when loading.
- **Single experiments.** Each ISH experiment was registered on its own. Small
  nuclei in a single experiment can be off by a few hundred micrometres, so
  compare several experiments or genes before reading fine position from one.
- **Units.** Expression levels are not comparable across ISH probes, which is why
  each gene is scaled to its own maximum by default.

The step-by-step functions are {func}`bsv.find_expression_experiments` and
{func}`bsv.fetch_expression_data`; see the {doc}`api`. In MATLAB they are
`bsv.findExpressionExperiments` and `bsv.fetchExpressionData`.
