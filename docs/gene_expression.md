# Gene expression (ISH)

Plot gene expression from the [Allen Mouse Brain Atlas](https://mouse.brain-map.org/)
in situ hybridization data ([Lein et al., Nature, 2007](https://doi.org/10.1038/nature05453))
through a target region, on the same slices as the projection plots.

```{image} ../images/docs/plot_expression_CP.png
:width: 100%
```
*Expression of Drd1, Drd2 and Rorb in caudate putamen (CP), across 8 evenly spaced coronal slices. Each row is scaled to its own maximum.*

**Python** (not yet available in MATLAB):
```python
expr = bsv.load_expression(
    ['Drd1', 'Drd2', 'Rorb'],   # gene acronyms, as on mouse.brain-map.org
    plane=None,                 # 'coronal' / 'sagittal' to use only those ISH experiments
    metric='energy')            # 'energy' (default), 'density' or 'intensity'

(expr_array,    # ndarray (n_bins x n_bins x genes x n_slices): binned expression per slice
 expr_coords    # list of bin edge arrays: spatial coordinates of each slice panel
) = expr.plot(
    'CP',                     # target region acronym to visualize
    slices=8,                 # same options as proj.plot
    normalize_by_gene=True)   # scale each gene (row) to its own maximum
```

`expr.data` is an AP x DV x ML x genes array on the same 100 µm grid as `proj.data`,
so expression and projection density can be compared voxel by voxel. `expr.experiments`
lists the ISH experiments that were averaged for each gene.

Things to know about the data:

- **Resolution.** The Allen expression grids are 200 µm; they are upsampled
  (nearest neighbour) to the 100 µm projection grid.
- **Coverage.** Coronal ISH series cover both hemispheres but exist for about 4000
  genes; sagittal series exist for about 20000 genes and cover one hemisphere.
  All available experiments for a gene are averaged, ignoring voxels without data
  (`NaN` in `expr.data`), and plots average the two hemispheres.
- **Registration.** The ISH data were registered to the original Nissl-based Allen
  Reference Atlas, not to the CCFv3 that the region outlines come from. Expect an
  offset of up to a few hundred micrometres at region borders.
- **Units.** Expression levels are not comparable across ISH probes, which is why
  each gene is scaled to its own maximum by default.

The step-by-step functions are {func}`bsv.find_expression_experiments` and
{func}`bsv.fetch_expression_data`; see the {doc}`api`.
