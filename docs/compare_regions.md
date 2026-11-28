# Compare regions

Plot projections from grouped source regions, or to multiple target regions side by side.

```{image} ../images/docs/plot_grouped_VIS_CP.png
:width: 100%
```
*Projections to caudate putamen from grouped visual areas: VISp (top), VISl+VISal (middle), remaining visual areas (bottom).*

**Python:**
```python
# Group source regions (groups assigns each region to a display row)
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

`proj.plot` (`bsv.plot`) labels each row with the regions in its group; the grouping
is remembered from `bsv.load`, so it does not need to be passed again.

## Connectivity matrix

Summarise many sources and targets in one heatmap: one row per source region, one
column per target region.

**Python:**
```python
sources = ['VISp', 'VISl', 'VISam', 'VISpm']

matrix, fig = bsv.plot_connectivity_matrix(
    {src: bsv.load(source=src) for src in sources},
    target_regions=['CP', 'ACB', 'SNr'],
    metric='mean')                       # 'mean', 'max' or 'volume'
```
