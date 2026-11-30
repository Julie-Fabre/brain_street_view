# Interactive slice viewer

`proj.plot_interactive` lets you scroll through the brain, slice by slice, and
see what several source regions send to one target region. Each source region
has its own colour.

It opens a slider in Jupyter that moves from the front of the brain to the back.
On each coronal slice, over the atlas outlines, you see:

- the projections inside the target region, in the colour of their source
  region (the stronger the projection, the more solid the colour), and
- the injection sites, as dots whose size reflects the injection volume. They
  appear on the slices where the injections actually are.

```{image} ../images/docs/upstream_projectome_scroll.gif
:width: 100%
```
*Projections into the caudate putamen (CP) from visual (VISam) and somatosensory
(SSp-m) cortex. In Jupyter you drive this with the slider. The injection sites are
further back in the brain, so their dots show up on later slices.*

**Python:**
```python
import bsv

# Load experiments injected in the chosen source regions
proj = bsv.load(source=['VISam', 'SSp-m'])   # one colour per region

# Open the slider (in a Jupyter notebook)
proj.plot_interactive('CP')                  # region whose incoming projections are shown
```

For a paper you will want a single slice as a still figure. Pass `static_ap`, the
slice position from the front of the brain in units of 100 µm, and optionally
`save_path`:

```python
proj.plot_interactive('CP', static_ap=55, save_path='projectome_CP_ap55.svg')
```

Not sure which source regions to show? {func}`bsv.fetch_upstream_regions` lists
every region that projects to your target, so you can pick from them. The
function doing the drawing is {func}`bsv.plot_upstream_projectome`.

There is a similar viewer for gene expression; see {doc}`gene_expression`.
