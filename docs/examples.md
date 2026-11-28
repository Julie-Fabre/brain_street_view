# Example usage

Brain Street View has been used in published neuroscience research. Below are examples showing how BSV was applied in each study. Each assumes the folders have been set once with `bsv.set_paths(atlas=..., cache=...)`.

---

## Mapping dopaminergic projections to the striatum

Pan-Vazquez et al. (2025) used BSV to map and visualize projection patterns from the ventral tegmental area (VTA) to the striatum, characterizing the spatial organization of dopaminergic inputs to the caudate putamen.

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

Song & Peters (2025) used BSV to examine how prefrontal cortex projects to the striatum, comparing projection patterns across cortical regions involved in cross-modal sensorimotor learning.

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

Piantadosi et al. (2025) used BSV to visualize amygdala projection patterns to understand the anatomical connectivity underlying risk-sensitive choice behavior.

> Piantadosi, P. T., Coden, K. M., Choi, H., et al. *Risk reshapes amygdala representation of choice.* bioRxiv (2025). [DOI: 10.1101/2025.10.06.680813](https://doi.org/10.1101/2025.10.06.680813)

```python
import bsv

# Find and load basolateral amygdala injection experiments
proj = bsv.load(source=['BLA'])

# Visualize amygdala projections
proj.plot('CP')
```

---

If you use Brain Street View in your research, please cite it using the [CITATION.cff](https://github.com/Julie-Fabre/brain_street_view/blob/main/CITATION.cff) file. To add your paper here, open a [GitHub issue](https://github.com/Julie-Fabre/brain_street_view/issues) or pull request.
