# Plot 3D projections

`proj.plot_3d` shows the injection sites and the target region together in 3D.

```{image} ../images/docs/plot_3d_VISam_CP.png
:width: 60%
:align: center
```
*3D rendering of VISam injection sites (dots) and caudate putamen (transparent volume).*

**Python:**
```python
proj = bsv.load(source=['VISam'])

proj.plot_3d(
    'CP',            # target region acronym
    animate=True)    # rotating animation (False for a still figure)
```

**MATLAB:**
```matlab
proj = bsv.load({'VISam'});

bsv.plot3D(proj, 'CP')   % target region acronym
```

In MATLAB the 3D plot needs [YAHT](https://github.com/Julie-Fabre/YAHT) on the path;
it draws the brain surface.
