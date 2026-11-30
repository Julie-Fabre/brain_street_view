---
title: 'Brain Street View: A MATLAB and Python package for visualizing and analyzing Allen Mouse Brain connectivity and gene expression data'
tags:
  - Python
  - MATLAB
  - neuroscience
  - connectomics
  - Allen Brain Atlas
  - mouse brain
  - gene expression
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
date: 29 November 2026
bibliography: paper.bib
---

# Summary

The Allen Mouse Brain Connectivity Atlas [@Oh2014] maps the axonal projections of the mouse brain. Each experiment is an injection of an anterograde viral tracer into one brain region, followed by imaging of the labelled axons throughout the brain. Brain Street View (BSV) is a MATLAB and Python package for working with these data. It finds the experiments with injections in a region of interest, downloads their projection density maps, and plots the projections to any target region in two or three dimensions. Experiments can be normalized, grouped by source region or by injection location, and thresholded. BSV also loads gene expression from the Allen Mouse Brain Atlas in situ hybridization (ISH) data [@Lein2007], either as 3D expression grids or as the original tissue sections, and shows it on the same atlas, so that the projections to a region can be compared with the genes expressed there.

# Statement of need

A common question in systems neuroscience is which part of a structure receives input from a given region: for example, where in the striatum visual cortex projects. The Allen Connectivity Atlas [@Oh2014] contains the data to answer it, but getting from the question to a figure takes several steps. One has to query the Allen API for the relevant experiments, download a volume for each, normalize them so that injections of different sizes can be compared, place them in the Common Coordinate Framework [@Wang2020], and restrict the plot to the target region. The Allen SDK [@allensdk] gives access to the data but leaves analysis and plotting to the user, and brainrender [@brainrender] renders brain regions and data in 3D but does not retrieve or quantify projections.

BSV does these steps together. It:

- finds connectivity experiments by injection region and transgenic mouse line;
- downloads and caches their projection density maps, and normalizes them by injection volume;
- plots projections on coronal or sagittal slices restricted to a target region, and renders injection sites and target regions in 3D;
- thresholds projections by absolute value, percentile, z-score or relative value;
- loads Allen ISH gene expression [@Lein2007] for any gene on the same grid and slices as the projections, and displays the tissue sections with atlas outlines.

BSV is written for neuroscientists who study circuits in the mouse brain and want to look up and compare projections. It is available in MATLAB and Python, the two languages most used in the field.

# State of the field

To our knowledge, no other tool takes a source region and a target region and returns the projections between them. The Allen SDK [@allensdk] is the Python interface to the Allen Institute APIs: it provides the data, and leaves selecting experiments, normalizing, comparing and plotting them to the user. brainrender [@brainrender] renders neuroanatomical data in 3D, but does not retrieve or quantify projections. The BrainGlobe Atlas API [@brainglobe] gives a common interface to many brain atlases, and has no functions for connectivity experiments. The MouseLight project [@mouselight] provides reconstructions of single neurons, a different kind of data from the population projection densities of the Allen atlas. None of these has a MATLAB version.


# Software design

Two design decisions are worth explaining.

*Interface levels.* Most users call `bsv.load`, which returns an object that keeps track of the atlas, the normalization and the grouping of the experiments, and then plot from it (`proj.plot('CP')`). The functions underneath remain public and take every argument explicitly, for users who want more control or want to inspect intermediate results. This duplicates some code, but the common case stays short and nothing is hidden.

*Small cached data.* BSV works on the 100 µm projection grids that the Allen Institute precomputes, not on the full-resolution image stacks. Each experiment is then a few megabytes rather than gigabytes, and every download is stored on disk, so later runs need no network connection. The cost is resolution, which matters little for projections between regions. Where it does matter, for gene expression, BSV fetches the full-resolution section images on demand.


The projection workflow has three steps:

1. **Finding experiments**: `find_connectivity_experiments` queries the Allen API by source region, transgenic line and injection parameters, and returns a list of experiment IDs.
2. **Fetching data**: `fetch_connectivity_data` downloads the projection density volume of each experiment, caches it and normalizes it. Experiments can be pooled by source region, or grouped by the location of the injection site along any axis, so that the topography of a projection can be examined (\autoref{fig:ap_grouped}).
3. **Plotting**: `plot_connectivity` draws slices restricted to the target region (\autoref{fig:plot2d}), and `plot_connectivity_3d` renders injection sites and regions in 3D (\autoref{fig:plot3d}). `plot_upstream_projectome` is an interactive coronal viewer that overlays the projections to a target region from several source regions, each in its own colour, together with their injection sites (\autoref{fig:projectome}). `threshold_connectivity` keeps only the strongest signal, by one of several criteria.

Gene expression follows the same pattern (`bsv.load_expression`, then `expr.plot`), with two differences. First, the ISH data were registered to an earlier (2011) Allen reference atlas, not to the Common Coordinate Framework used for the projections. BSV therefore draws region outlines for expression from the 2011 atlas by default, and the documentation describes the 100--300 µm differences between the two. Second, the Allen alignment of individual tissue sections is often 100--200 µm off. BSV can re-register each series of sections, and then each section, to the Nissl volume of the atlas with elastix [@elastix] (\autoref{fig:ish}). The registration uses only the appearance of the tissue, so it works for any gene. It is an optional dependency, which keeps the core installation small. On marker genes, it brings the outline of the expected region to a median of about 60 µm from the labelled cells. The documentation reports the errors that remain and the cases in which registration does not help.

![Interactive upstream projectome (`plot_upstream_projectome`), one coronal slice. Projections into the caudate putamen from antero-medial visual cortex (VISam) and primary somatosensory cortex, mouth region (SSp-m) are overlaid in distinct colours on the atlas boundaries. In the widget a slider scrolls through the brain.\label{fig:projectome}](images/docs/plot_upstream_projectome_CP.png){ width=75% }

![3D rendering of VISam injection sites (teal dots) in a transparent mouse brain, with the caudate putamen in blue. Dot size reflects injection volume.\label{fig:plot3d}](images/docs/plot_3d_VISam_CP.png){ width=60% }

![Projections to the caudate putamen (CP) from four cortical areas (`bsv.load(source=[...], separate=True)`, then `proj.plot('CP')`), on six evenly spaced coronal slices. Each row is one source region, scaled to its own maximum: primary visual (VISp), antero-medial visual (VISam), anterior cingulate (ACA) and secondary motor (MOs) cortex target different parts of the CP.\label{fig:plot2d}](images/docs/plot_separate_cortex_CP.png)

![Projections from visual cortex to the caudate putamen, grouped by the anterior-posterior (AP) location of the *injection site* in three equal-width levels. Each row is one level, labelled with its mean injection AP coordinate (µm; larger is more posterior): more posterior injections project to more posterior CP.\label{fig:ap_grouped}](images/docs/plot_ap_grouped_VIS_CP.png)

![Gene expression from Allen ISH tissue sections. **A**: the sections themselves (`expr.plot_sections`), here Prox1 through the dentate gyrus at 4 µm per pixel, with the granule cell layer outlined after registering each section to the atlas. **B**: one coronal level of the interactive viewer (`expr.plot_interactive`), with the expression detected in the sections of Prox1 (dentate gyrus), Rgs9 (striatum) and Slc17a6 (thalamus) drawn in one colour per gene on the atlas outlines.\label{fig:ish}](images/docs/fig_paper_ish.png)

# Research impact statement

BSV has been used in four studies so far. @PanVazquez2025 used it to characterize dopaminergic projections from the ventral tegmental area to the striatum. @Song2025 examined projections from prefrontal cortex to the striatum in a study of cross-modal sensorimotor learning. @Piantadosi2025 visualized the connectivity of the amygdala in a study of risk-based decision making. @Fabre2026 mapped projections from visual cortex to the striatum in a study of how the basal ganglia transform visual identity into behavioral relevance.

# AI usage disclosure

Brain Street View was designed and written by J.M.J.F. as a MATLAB package, without AI tools. Generative AI was used later, through Claude Code (Anthropic), for two parts of the work. Claude Opus assisted with translating the MATLAB code into Python; J.M.J.F. guided the translation and debugged the resulting Python version. Claude Fable 5.2 assisted with the gene expression module (in Python and MATLAB) and its tests, and with drafting the documentation and parts of this manuscript. J.M.J.F. defined the scientific aims and the design of the software, guided all AI-assisted work, validated its results, and reviewed and revised all AI-generated code, documentation and text.

# Author contributions

J.M.J.F. conceived, designed and wrote the software, in MATLAB and Python, and wrote the manuscript. M.B. implemented the upstream analysis in the Python package (finding the regions that project to a target region through the Allen API, and the upstream projectome plot), and improved the README, documentation and example notebook.

# Acknowledgements

We thank the Allen Institute for Brain Science for making the Mouse Brain Connectivity Atlas, the Mouse Brain in situ hybridization atlas and the Common Coordinate Framework openly available. J.M.J.F. was supported by a Wellcome Trust PhD Studentship, a MathWorks Grant, and by Schmidt Science Fellows, in partnership with the Rhodes Trust.

# References
