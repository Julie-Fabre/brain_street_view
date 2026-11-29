"""Brain Street View example script (Python counterpart of +bsv/example.m)."""
import bsv

# Local folders - update these to match your setup (or set the BSV_ATLAS_PATH /
# BSV_CACHE_PATH environment variables and delete this call)
bsv.set_paths(atlas='/path/to/allenCCF',   # atlas files are downloaded here on first use
              cache='/path/to/AllenQueries')  # downloaded experiments are cached here

# Regions, using Allen Atlas acronyms (https://connectivity.brain-map.org/)
source_regions = ['VISp', 'VISl', 'VISal', 'VISam', 'VISpl', 'VISpm', 'VISli', 'VISpor']
target_region = 'CP'

# 1. Find experiments and load their projection data
proj = bsv.load(source=source_regions,
                mouse_line='',                    # '' = all lines, '0' = wild-type only
                primary_injection=True,           # only primary injection sites
                normalization='injectionVolume',  # or 'none'
                subtract_other_hemisphere=False)
print(proj)

# 2. Plot projections to the target region (2D)
proj.plot(target_region, slices=10, pixels=15, plane='coronal', smoothing=2)

# 3. Plot the signal inside the injected regions, one row per region
proj.plot_injections()

# 4. 3D plot of the injection sites and the target region
proj.plot_3d(target_region, animate=False)

# 5. One row per group of source regions
grouped = bsv.load(source=source_regions, groups=[1, 2, 2, 3, 3, 3, 3, 3])
grouped.plot(target_region)

# 6. Threshold: keep the top 10% of pixels
proj.threshold(target_region, 90, method='percentile')

# 7. Connectivity matrix heatmap: one row per source, one column per target
matrix, fig = bsv.plot_connectivity_matrix(
    {src: bsv.load(source=src) for src in ['VISp', 'VISl', 'VISam', 'VISpm']},
    target_regions=['CP', 'ACB', 'SNr'],
    metric='mean',
    cmap='viridis',
    annotate=True,
    title='Visual Areas → Subcortical Targets')

# 8. Gene expression (Allen ISH): Prox1, a marker of dentate gyrus granule cells
expr = bsv.load_expression('Prox1')
expr.plot_sections('DG-sg', slices=6)          # full-resolution ISH sections, granule cell layer outlined
# (outlines are refined from the tissue if itk-elastix is installed: pip install itk-elastix;
#  expect them to be accurate to roughly 50-100 um, see docs/gene_expression.md)
expr.plot_slices('DG', slices=6, margin=500)   # the 200 um expression grid, same region
expr.plot('DG')                                # grid masked to the region, like proj.plot
