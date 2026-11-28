# Plot 3D projections

Render injection sites and target regions as 3D isosurfaces overlaid on atlas anatomy.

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
    animate=True)    # rotating animation (False for static figure)
```

**MATLAB:**
```matlab
proj = bsv.load({'VISam'});

bsv.plot3D(proj, 'CP')   % target region acronym
```

The MATLAB 3D plot needs [YAHT](https://github.com/Julie-Fabre/YAHT) on the path, for
the brain surface.
