# Examples from published work

Here is how a few studies have used Brain Street View, with the code to make a similar figure. Each example assumes you have already set your folders with `bsv.set_paths(atlas=..., cache=...)`.

---

## Mapping dopaminergic projections to the striatum

Pan-Vazquez et al. (2025) mapped where the ventral tegmental area (VTA) projects within the striatum, to describe how dopamine inputs to the caudate putamen are organised in space.

> Pan-Vazquez, A., Zimmerman, C. A., McMannon, B., Fabre, J. M. J., et al. *VTA dopamine neuron activity produces spatially organized value representations.* bioRxiv (2025). [DOI: 10.1101/2025.11.04.685995](https://doi.org/10.1101/2025.11.04.685995)

```python
import bsv

# Find and load VTA injection experiments (normalized by injection volume)
proj = bsv.load(source=['VTA'])

# Visualize projections to caudate putamen
proj.plot('CP')

# 3D rendering
proj.plot_3d('CP')
```

---

## Prefrontal-striatal projections in sensorimotor learning

Song & Peters (2025) compared how different parts of prefrontal cortex project to the striatum, in a study of learning across sensory modalities.

> Song, D. & Peters, A. J. *Prefrontal cortex and striatum dissociate modality and learning order in cross-modal sensorimotor learning.* bioRxiv (2025). [DOI: 10.1101/2025.11.10.687671](https://doi.org/10.1101/2025.11.10.687671)

```python
import bsv

# Find and load prefrontal cortex injection experiments, one row per region
proj = bsv.load(source=['PL', 'ILA', 'ACAd', 'ACAv'], separate=True)

# Compare projections to striatum across prefrontal regions
proj.plot('CP')
```

---

## Amygdala connectivity in risk-based decision making

Piantadosi et al. (2025) looked at where the amygdala projects, to understand the anatomy behind choices made under risk.

> Piantadosi, P. T., Coden, K. M., Choi, H., et al. *Risk reshapes amygdala representation of choice.* bioRxiv (2025). [DOI: 10.1101/2025.10.06.680813](https://doi.org/10.1101/2025.10.06.680813)

```python
import bsv

# Find and load basolateral amygdala injection experiments
proj = bsv.load(source=['BLA'])

# Visualize amygdala projections
proj.plot('CP')
```

---

If you use Brain Street View in your own work, please cite it; the details are in [CITATION.cff](https://github.com/Julie-Fabre/brain_street_view/blob/main/CITATION.cff). We would be glad to add your paper here: open a [GitHub issue](https://github.com/Julie-Fabre/brain_street_view/issues) or a pull request.
