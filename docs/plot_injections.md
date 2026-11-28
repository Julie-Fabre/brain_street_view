# Plot injection sites

Visualize where viral injections were placed, either one region at a time or combined.

```{image} ../images/docs/plot_injections_VISam.png
:width: 100%
```
*Injection sites in antero-medial visual cortex (VISam), shown across coronal slices.*

**Python:**
```python
proj = bsv.load(source=['VISp', 'VISl', 'VISal'])

# One figure, one row per source region
proj.plot_injections(
    slices=10,   # number of evenly spaced slices to display
    pixels=15)   # number of 2D histogram bins per axis per slice (bin size adapts to region extent)

# Or one figure per region (this also works for sagittal views)
for region in proj.source:
    proj.plot(region, plane='coronal')
```

**MATLAB:**
```matlab
proj = bsv.load({'VISp', 'VISl', 'VISal'});

% One figure per source region
for iRegion = 1:numel(proj.source)
    bsv.plot(proj, proj.source{iRegion})
end
```

Plotting the *source* region as the target shows the signal inside the injected area
itself.
