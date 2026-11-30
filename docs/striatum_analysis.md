# Striatum subregion analysis

The standard atlas treats the caudate putamen (CP) as one region. The Allen v2 atlas divides it, and the nucleus accumbens (NAc), into subregions. `bsv.analyze_cp_subregions` uses it to tell you how strongly each subregion is targeted, and can save the result as a CSV file.

```{image} ../images/docs/striatum_subregions.png
:width: 100%
```
*Mean fluorescence intensity per striatum subregion for projections from all visual cortical areas to CP and NAc. Subregions are defined by the Allen v2 atlas.*

You need the Allen v2 atlas files for this (`annotation_volume_v2_20um_by_index.npy` and `UnifiedAtlas_Label_ontology_v2.csv`). Unlike the main atlas, they are not downloaded for you: get them yourself and put them in their own folder, which you pass as `allen_atlas_path_v2`.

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
    allen_atlas_path_v2='/path/to/allenCCF_v2')  # folder with the v2 atlas files (download them yourself)

# Export to CSV
subregion_results, global_results = bsv.analyze_cp_subregions(
    proj_matrix, proj_coords,
    allen_atlas_path_v2='/path/to/allenCCF_v2',
    save_csv_path='/path/to/output.csv')
```

The CSV has one row per subregion, sorted from strongest to weakest, with two
columns: `GlobalMeanIntensity`, the average projection signal over all the
voxels of that subregion, and `TotalVoxelCount`. A second file, `*_nonzero.csv`,
lists only the subregions that received any signal.

The two returned values hold the same numbers at two levels of detail:
`global_results` has one value per subregion, and `subregion_results` breaks
that down by group (for example by injection position) and by slice.

**MATLAB:**
```matlab
proj = bsv.load({'VISp', 'VISl', 'VISal', 'VISam'});

[projMatrix, projCoords] = bsv.plot(proj, 'CP');

[subResults, globalResults] = bsv.analyzeCPSubregions(projMatrix, projCoords, ...
    allenAtlasPath_v2, [], proj.source, [], csvPath);
```

{func}`bsv.plot_connectivity_with_subregion_analysis` does the plot and the
analysis in one call, if you are using the lower-level functions.
