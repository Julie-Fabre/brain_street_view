# Threshold projections

Identify significant projection signals using absolute, percentile, z-score, or relative thresholds.

```{image} ../images/docs/threshold_VISam_CP.png
:width: 100%
```
*VISam projections to CP thresholded at the 90th percentile. Red dots mark voxels above threshold.*

**Python:**
```python
proj = bsv.load(source=['VISam'])

# Percentile - keep top 10% of voxels
proj.threshold(
    'CP',                  # target region acronym
    90,                    # threshold value (interpretation depends on method)
    method='percentile',   # 'percentile', 'absolute', 'zscore', or 'relative'
    slices=10,             # number of evenly spaced slices to display
    pixels=15,             # number of 2D histogram bins per axis per slice (bin size adapts to region extent)
    plane='coronal',       # 'coronal' or 'sagittal'
    smoothing=2)           # Gaussian smoothing sigma in bins (0 for none)

# method options:
#   'percentile' - keep voxels above the Nth percentile (90 → top 10%)
#   'absolute'   - raw density cutoff
#   'zscore'     - z-score cutoff
#   'relative'   - fraction of max (threshold between 0 and 1)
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

Only the region and the threshold are required: `proj.threshold('CP', 90)`.
