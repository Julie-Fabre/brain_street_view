# Compare regions

You can compare projections from several source regions, or to several target regions, in one go.

```{image} ../images/docs/plot_grouped_VIS_CP.png
:width: 100%
```
*Projections to caudate putamen from grouped visual areas: VISp (top), VISl+VISal (middle), remaining visual areas (bottom).*

**Python:**
```python
# Give each source region a group number: regions with the same number share a row
proj = bsv.load(
    source=['VISp', 'VISl', 'VISal', 'VISam', 'VISpl', 'VISpm', 'VISli', 'VISpor'],
    groups=[1,      2,      2,       3,       3,       3,       3,       3      ])
#           row 1   row 2   row 2    row 3    row 3    row 3    row 3    row 3

# Plot - one row per group
proj.plot('CP')

# One row per source region instead
bsv.load(source=['VISp', 'VISl', 'VISam'], separate=True).plot('CP')

# Compare multiple target regions (one figure per target)
proj.plot(['CP', 'ACB'])
```

**MATLAB:**
```matlab
proj = bsv.load({'VISp', 'VISl', 'VISal', 'VISam'}, ...
    'Groups', [1, 1, 2, 2]);       % group assignments (one row per unique value)

bsv.plot(proj, 'CP')               % one row per group
bsv.plot(proj, {'CP', 'ACB'})      % one figure per target region
```

Each row is labelled with the regions in its group. The grouping is remembered
from `bsv.load`, so you don't pass it again when plotting.

## Connectivity matrix

When you have many sources and targets, a matrix is easier to read than rows of
slices: one row per source region, one column per target region.

**Python:**
```python
sources = ['VISp', 'VISl', 'VISam', 'VISpm']

matrix, fig = bsv.plot_connectivity_matrix(
    {src: bsv.load(source=src) for src in sources},
    target_regions=['CP', 'ACB', 'SNr'],
    metric='mean')                       # 'mean', 'max' or 'volume'
```
