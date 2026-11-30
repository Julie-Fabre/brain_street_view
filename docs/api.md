# API Reference

Complete reference for all public functions in Brain Street View.

## Short form

Set the folders once, load once, then plot from the result.

```{eval-rst}
.. autofunction:: bsv.set_paths
.. autofunction:: bsv.get_paths
.. autofunction:: bsv.load
.. autoclass:: bsv.Projections
   :members: plot, plot_3d, threshold, plot_injections, plot_interactive
```

The sections below are the step-by-step functions that the short form calls.

## Experiment discovery

```{eval-rst}
.. autofunction:: bsv.find_connectivity_experiments
.. autofunction:: bsv.fetch_upstream_regions
```

## Data retrieval

```{eval-rst}
.. autofunction:: bsv.fetch_connectivity_data
.. autofunction:: bsv.fetch_connectivity_images
.. autofunction:: bsv.fetch_connectivity_summary
```

## Visualization

```{eval-rst}
.. autofunction:: bsv.plot_connectivity
.. autofunction:: bsv.plot_connectivity_3d
.. autofunction:: bsv.plot_connectivity_matrix
.. autofunction:: bsv.plot_connectivity_multi_region
.. autofunction:: bsv.plot_injections_combined
.. autofunction:: bsv.plot_multi_region_injections
.. autofunction:: bsv.plot_upstream_projectome
.. autofunction:: bsv.threshold_connectivity
```

## Gene expression (ISH)

```{eval-rst}
.. autofunction:: bsv.load_expression
.. autoclass:: bsv.Expression
   :members: plot, plot_slices, plot_sections, plot_interactive
.. autofunction:: bsv.find_expression_experiments
.. autofunction:: bsv.fetch_expression_data
.. autofunction:: bsv.fetch_expression_images
```

The functions that line up ISH sections with the atlas. `plot_sections` and
`plot_interactive` call them for you; they need the optional `itk-elastix` package.
{doc}`gene_expression` explains what they do and how accurate the result is.

```{eval-rst}
.. autofunction:: bsv.expression_sections.align_series
.. autofunction:: bsv.expression_sections.align_section
.. autofunction:: bsv.expression_sections.image_to_reference
```

## Analysis

```{eval-rst}
.. autofunction:: bsv.analyze_cp_subregions
.. autofunction:: bsv.plot_connectivity_with_subregion_analysis
```

## Atlas utilities

```{eval-rst}
.. autofunction:: bsv.atlas_utils.get_atlas_files
.. autofunction:: bsv.atlas_utils.load_atlas
.. autofunction:: bsv.atlas_utils.load_structure_tree
.. autofunction:: bsv.atlas_utils.find_structure_indices
.. autofunction:: bsv.atlas_utils.get_structure_color
.. autofunction:: bsv.atlas_utils.load_projection_info
```
