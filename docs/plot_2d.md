# Plot 2D projections

Visualize projection density as 2D coronal or sagittal slices, masked to a target region.

```{image} ../images/docs/plot_2d_VISam_CP.png
:width: 100%
```
*Projections from antero-medial visual cortex (VISam) to caudate putamen (CP), shown across 10 evenly spaced coronal slices.*

**Python:**
```python
proj = bsv.load(source=['VISam'])

(proj_array,    # ndarray (n_bins x n_bins [x groups] x n_slices): binned projection density per slice
 proj_coords    # list of bin edge arrays: spatial coordinates of each slice panel
) = proj.plot(
    'CP',              # target region acronym to visualize
    slices=10,         # number of evenly spaced slices to display
    pixels=15,         # number of 2D histogram bins per axis per slice (bin size adapts to region extent)
    plane='coronal',   # 'coronal' or 'sagittal'
    smoothing=2)       # Gaussian smoothing sigma in bins (0 for none)
```

**MATLAB:**
```matlab
proj = bsv.load({'VISam'});

[projArray, ...   % binned projection density per slice
 projCoords ...   % cell array of bin edge arrays: spatial coordinates of each slice panel
] = bsv.plot(proj, ...
    'CP', ...               % target region acronym to visualize
    'Slices', 10, ...       % number of evenly spaced slices to display
    'Pixels', 15, ...       % number of 2D histogram bins per axis per slice (bin size adapts to region extent)
    'Plane', 'coronal', ... % 'coronal' or 'sagittal'
    'Smoothing', 2);        % Gaussian sigma in bins (0 for none)
```

Every option has a default, so `proj.plot('CP')` and `bsv.plot(proj, 'CP')` are enough
for a first look.

Use `custom_slices` (`'CustomSlices'`) to plot specific ARA slice levels instead of
evenly spaced ones, with `slice_averaging` (`'SliceAveraging'`) to average
neighbouring slices around each.

The step-by-step functions ({func}`bsv.fetch_connectivity_data`, {func}`bsv.plot_connectivity`, ...) remain available if you prefer to pass everything explicitly; see the {doc}`api`.
