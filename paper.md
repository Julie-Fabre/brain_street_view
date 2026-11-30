---
title: 'Brain Street View: A MATLAB and Python package for visualizing and analyzing Allen Mouse Brain Connectivity Atlas data'
tags:
  - Python
  - MATLAB
  - neuroscience
  - connectomics
  - Allen Brain Atlas
  - mouse brain
  - striatum
  - visualization
authors:
  - name: Julie M. J. Fabre
    orcid: 0000-0003-0550-0410
    corresponding: true
    affiliation: 1
  - name: Maxime Beau
    orcid: 0000-0002-8907-6612
    affiliation: "1, 2"
affiliations:
  - name: Princeton Neuroscience Institute, Princeton University, Princeton, NJ, United States
    index: 1
    ror: 00hx57361
  - name: Howard Hughes Medical Institute, United States
    index: 2
    ror: 006w34k90
date: 22 March 2026
bibliography: paper.bib
---

# Summary

Brain Street View (BSV) is a MATLAB and Python package for loading, visualizing, and analyzing data from the Allen Mouse Brain Connectivity Atlas [@Oh2014]. The Allen Connectivity Atlas is a widely used resource containing hundreds of anterograde tracing experiments that map mesoscale axonal projections across the mouse brain. BSV provides a streamlined pipeline to query experiments via the Allen Institute API, download and cache projection density maps, and produce publication-ready 2D and 3D visualizations of connectivity patterns. The package includes tools for normalizing data across experiments, comparing source regions, and thresholding projection signals. It can also load gene expression from the Allen Mouse Brain Atlas in situ hybridization (ISH) data [@Lein2007] and show it on the same atlas, from the 3D expression grids down to the individual tissue sections, so that the connectivity of a region can be read alongside its molecular makeup.

# Statement of need

The Allen Mouse Brain Connectivity Atlas [@Oh2014] is one of the most comprehensive resources for understanding mesoscale wiring in the mouse brain. However, working with this data requires navigating complex API queries, handling large volumetric image data, aligning data to standardized coordinate frameworks [@Wang2020], and producing clear visualizations. While the Allen Institute provides a general-purpose Python SDK [@allensdk], and tools such as brainrender [@brainrender] offer powerful 3D visualization, there is a gap for a lightweight, focused tool that goes from data retrieval to figures of projection patterns to specific target regions.

BSV fills this gap by providing an end-to-end pipeline that:

- Queries the Allen API for connectivity experiments by injection region and transgenic mouse line.
- Downloads and caches projection density maps, normalized by injection volume.
- Generates 2D coronal and sagittal slice views masked to a region of interest, and 3D renderings of injection sites and target regions.
- Offers multiple thresholding methods (absolute, percentile, z-score, relative) to isolate the strongest projection signals.
- Loads Allen ISH gene expression [@Lein2007] for any gene, on the same grid and slices as the projection data, and displays the underlying tissue sections with atlas outlines.

BSV is aimed at systems neuroscientists who study circuit-level connectivity in the mouse brain and need to quickly retrieve, visualize, and compare projection data from the Allen Atlas, in either of the two most common programming environments in the field.

# State of the field

Several tools exist for working with Allen Brain Atlas data. The Allen SDK [@allensdk] provides comprehensive Python bindings for all Allen Institute APIs but requires users to write their own visualization and analysis code. brainrender [@brainrender] offers sophisticated 3D neuroanatomical visualization but focuses on rendering rather than the data retrieval and quantitative analysis pipeline. The BrainGlobe Atlas API [@brainglobe] provides a unified interface for accessing multiple brain atlases and integrates with tools for cell detection and registration, but does not include connectivity-specific retrieval or analysis workflows. The Janelia MouseLight project [@mouselight] offers single-neuron reconstructions and a complementary view of connectivity at the individual-cell level, rather than the population-level projection density maps provided by the Allen Atlas. BSV is distinguished by its focus on the complete workflow from API query to publication-ready figure, its lightweight dependencies, and its availability in both MATLAB and Python. We built it as a separate package rather than contributing to these projects because none of them has a MATLAB counterpart, and because a region-to-region projection figure is a narrower task than any of them is designed around: here it takes three lines, with no rendering engine or atlas framework to install.

# Software design

Three choices shape the package.

*Two levels of interface.* Most users call `bsv.load`, which returns an object that remembers the atlas, the normalization and the grouping of the experiments, and plot from it (`proj.plot('CP')`). The functions underneath remain public and take every argument explicitly, for users who need control or want to inspect intermediate results. This costs some duplication but keeps the common case to a few lines without hiding what is done.

*Small data, cached.* BSV works on the 100 µm projection grids that the Allen Institute precomputes, rather than on full-resolution image stacks. Each experiment is then a few megabytes instead of gigabytes, and every download is stored on disk so that later runs need no network. The price is resolution, which matters little for region-to-region projections; where it does matter, for gene expression, BSV fetches the full-resolution section images on demand.

*The same package twice.* The MATLAB and Python versions share function names, arguments and defaults, so that a figure can be reproduced in either. This doubles the maintenance, which we accept because laboratories in this field are split between the two languages.

The projection workflow has three steps:

1. **Experiment discovery**: `find_connectivity_experiments` queries the Allen API with filters for source region, transgenic line, and injection parameters, returning a list of experiment IDs.
2. **Data retrieval**: `fetch_connectivity_data` downloads and caches the projection density volume of each experiment and normalizes it. Experiments can be grouped by injection-site location along any axis, or pooled by source region, so that projection topography can be compared across injection sites (\autoref{fig:ap_grouped}).
3. **Visualization**: `plot_connectivity` generates 2D slice views with region masking (\autoref{fig:plot2d}), and `plot_connectivity_3d` 3D renderings (\autoref{fig:plot3d}). An interactive coronal viewer, `plot_upstream_projectome`, overlays the projections converging on a target region from several source regions, each in its own colour, with their injection sites (\autoref{fig:projectome}). A further function, `threshold_connectivity`, keeps the strongest signal by several criteria.

Gene expression follows the same pattern (`bsv.load_expression`, then `expr.plot`), with two further decisions. The ISH data were registered to an earlier (2011) Allen reference atlas than the Common Coordinate Framework used for the projections, so BSV draws region outlines for expression from that atlas by default, and documents the 100--300 µm differences between the two. And because the Allen alignment of individual tissue sections is often 100--200 µm off, BSV can re-register each series, and then each section, to the atlas Nissl volume with elastix [@elastix] (\autoref{fig:ish}). This step uses only the appearance of the tissue, so it applies to any gene; it is an optional dependency, to keep the core installation light. On marker genes it brings outlines to a median of about 60 µm from the labelled cells, and the documentation states its limits.

![Interactive upstream projectome (`plot_upstream_projectome`), one coronal slice. Projections into the caudate putamen from antero-medial visual cortex (VISam) and primary somatosensory cortex, mouth region (SSp-m) are overlaid in distinct colours on the atlas boundaries. In the widget a slider scrolls through the brain.\label{fig:projectome}](images/docs/plot_upstream_projectome_CP.png){ width=75% }

![3D rendering of VISam injection sites (teal dots) in a transparent mouse brain, with the caudate putamen in blue. Dot size reflects injection volume.\label{fig:plot3d}](images/docs/plot_3d_VISam_CP.png){ width=60% }

![Projections to the caudate putamen (CP) from four cortical areas (`bsv.load(source=[...], separate=True)`, then `proj.plot('CP')`), on six evenly spaced coronal slices. Each row is one source region, scaled to its own maximum: primary visual (VISp), antero-medial visual (VISam), anterior cingulate (ACA) and secondary motor (MOs) cortex target different parts of the CP.\label{fig:plot2d}](images/docs/plot_separate_cortex_CP.png)

![Projections from visual cortex to the caudate putamen, grouped by the anterior-posterior (AP) location of the *injection site* in three equal-width levels. Each row is one level, labelled with its mean injection AP coordinate (µm; larger is more posterior): more posterior injections project to more posterior CP.\label{fig:ap_grouped}](images/docs/plot_ap_grouped_VIS_CP.png)

![Gene expression from Allen ISH tissue sections. **A**: the sections themselves (`expr.plot_sections`), here Prox1 through the dentate gyrus at 4 µm per pixel, with the granule cell layer outlined after registering each section to the atlas. **B**: one coronal level of the interactive viewer (`expr.plot_interactive`), with the expression detected in the sections of Prox1 (dentate gyrus), Rgs9 (striatum) and Slc17a6 (thalamus) drawn in one colour per gene on the atlas outlines.\label{fig:ish}](images/docs/fig_paper_ish.png)

# Research impact statement

BSV has been used in published neuroscience research to visualize and analyze projection data from the Allen Connectivity Atlas. It was used in Pan-Vazquez et al. [@PanVazquez2025] to characterize dopaminergic projections from the ventral tegmental area to the striatum, in Song and Peters [@Song2025] to examine prefrontal cortex projections to the striatum during cross-modal sensorimotor learning, and in Piantadosi et al. [@Piantadosi2025] to visualize amygdala connectivity patterns in the context of risk-based decision making, and in Fabre et al. [@Fabre2026] to map visual cortical projections to the striatum in a study of how the basal ganglia transform visual identity into behavioral relevance.

# AI usage disclosure

Brain Street View was designed and written by J.M.J.F. as a MATLAB package, without AI tools. Generative AI was used later, through Claude Code (Anthropic), for two parts of the work. Claude Opus assisted with translating the MATLAB code into Python; J.M.J.F. guided the translation and debugged the resulting Python version. Claude Fable 5.2 assisted with the gene expression module (in Python and MATLAB) and its tests, and with drafting the documentation and parts of this manuscript. J.M.J.F. defined the scientific aims and the design of the software, guided all AI-assisted work, validated its results, and reviewed and revised all AI-generated code, documentation and text.

# Author contributions

J.M.J.F. conceived, designed and wrote the software, in MATLAB and Python, and wrote the manuscript. M.B. implemented the upstream analysis in the Python package (finding the regions that project to a target region through the Allen API, and the upstream projectome plot), and improved the README, documentation and example notebook.

# Acknowledgements

We thank the Allen Institute for Brain Science for making the Mouse Brain Connectivity Atlas, the Mouse Brain in situ hybridization atlas and the Common Coordinate Framework openly available. J.M.J.F. was supported by a Wellcome Trust PhD Studentship, a MathWorks Grant, and by Schmidt Science Fellows, in partnership with the Rhodes Trust.

# References
