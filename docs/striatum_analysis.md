# Striatum subregion analysis

Break down projection density by anatomical subdivisions of the caudate putamen (CP) and nucleus accumbens (NAc) using the Allen v2 atlas, with optional CSV export.

```{image} ../images/docs/striatum_subregions.png
:width: 100%
```
*Mean fluorescence intensity per striatum subregion for projections from all visual cortical areas to CP and NAc. Subregions are defined by the Allen v2 atlas.*

Requires the Allen v2 atlas files (`annotation_volume_v2_20um_by_index.npy` and `UnifiedAtlas_Label_ontology_v2.csv`) placed in a separate directory (`allen_atlas_path_v2`). These files must be downloaded manually — they are not auto-downloaded.

**Python:**
```python
proj = bsv.load(source=['VISp', 'VISl', 'VISal', 'VISam', 'VISpl', 'VISpm', 'VISli', 'VISpor'])

# First get the projection matrix from the 2D plot
(proj_matrix,   # ndarray: binned projection density per slice
 proj_coords    # list of bin edge arrays: spatial coordinates of each slice panel
) = proj.plot('CP')

# Analyze subregions
(subregion_results,  # dict: mean fluorescence per CP/NAc subregion per group
 global_results      # dict: whole-region summary statistics
) = bsv.analyze_cp_subregions(
    proj_matrix, proj_coords,
    allen_atlas_path_v2='/path/to/allenCCF_v2')  # v2 atlas dir — must be downloaded manually

# Export to CSV
subregion_results, global_results = bsv.analyze_cp_subregions(
    proj_matrix, proj_coords,
    allen_atlas_path_v2='/path/to/allenCCF_v2',
    save_csv_path='/path/to/output.csv')
```

The exported CSV contains one row per striatum subregion with its
`GlobalMeanIntensity` (mean projection fluorescence across all analysed voxels of that
subregion) and `TotalVoxelCount`, sorted from strongest to weakest. A companion
`*_nonzero.csv` is also written containing only subregions that received signal. The
returned `global_results` dict holds the same per-subregion summary intensities, while
`subregion_results` breaks them down per group (e.g. per injection-AP group) and per
slice.

**MATLAB:**
```matlab
proj = bsv.load({'VISp', 'VISl', 'VISal', 'VISam'});

[projMatrix, projCoords] = bsv.plot(proj, 'CP');

[subResults, globalResults] = bsv.analyzeCPSubregions(projMatrix, projCoords, ...
    allenAtlasPath_v2, [], proj.source, [], csvPath);
```

{func}`bsv.plot_connectivity_with_subregion_analysis` does the plot and the analysis in
one call, using the step-by-step arguments.
