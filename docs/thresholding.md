# Threshold projections

`proj.threshold` keeps only the voxels above a cutoff, so you can see where in the target region the projection is strongest.

```{image} ../images/docs/threshold_VISam_CP.png
:width: 100%
```
*VISam projections to CP thresholded at the 90th percentile. Red dots mark voxels above threshold.*

**Python:**
```python
proj = bsv.load(source=['VISam'])

# Keep the top 10% of voxels
proj.threshold(
    'CP',                  # target region acronym
    90,                    # threshold value (interpretation depends on method)
    method='percentile',   # 'percentile', 'absolute', 'zscore', or 'relative'
    slices=10,             # number of evenly spaced slices to display
    pixels=15,             # number of 2D histogram bins per axis per slice (bin size adapts to region extent)
    plane='coronal',       # 'coronal' or 'sagittal'
    smoothing=2)           # Gaussian smoothing sigma in bins (0 for none)

# What the threshold value means for each method:
#   'percentile' - keep voxels above this percentile (90 keeps the top 10%)
#   'absolute'   - keep voxels above this raw density
#   'zscore'     - keep voxels this many standard deviations above the mean
#   'relative'   - keep voxels above this fraction of the maximum (0 to 1)
```

**MATLAB:**
```matlab
proj = bsv.load({'VISam'});

bsv.threshold(proj, ...
    'CP', ...                    % target region acronym
    90, ...                      % threshold value
    'Method', 'percentile', ...  % 'percentile', 'absolute', 'zscore', or 'relative'
    'Slices', 10, ...            % number of evenly spaced slices to display
    'Pixels', 15, ...            % number of 2D histogram bins per axis per slice
    'Plane', 'coronal', ...      % 'coronal' or 'sagittal'
    'Smoothing', 2)              % smoothing sigma in bins
```

Only the region and the threshold are needed: `proj.threshold('CP', 90)`.

A note on wording: this is a cutoff on signal strength, not a statistical test.
A voxel above the threshold is one of the strongest, which is not the same as
being statistically significant.
