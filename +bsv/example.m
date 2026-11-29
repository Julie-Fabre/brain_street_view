%% Brain street view example script

% local folders - update these to match your setup. They are remembered
% across MATLAB sessions, so this only needs to be run once.
bsv.setPaths('Atlas', '/path/to/allenCCF', ...   % Allen CCF atlas files
    'Cache', '/path/to/AllenQueries');           % downloaded experiments are cached here

% regions, using Allen Atlas abbreviation conventions
sourceRegions = {'VISp', 'VISl', 'VISal', 'VISam', 'VISpl', 'VISpm', 'VISli', 'VISpor'};
targetRegion = 'CP';

%% 1. Find Allen connectivity experiments and load their projection data
% (if you already have experiment IDs, use bsv.load('ExperimentIDs', ids))
proj = bsv.load(sourceRegions, ...
    'MouseLine', '', ...                   % '' = all. use allen mouse line ids. '0' = wild-type
    'PrimaryInjection', true, ...          % only injections where the region was the primary site
    'Normalization', 'injectionVolume', ...% or 'none'
    'SubtractOtherHemisphere', false);

%% 2. Plot projection data (2D)
bsv.plot(proj, targetRegion, 'Slices', 10, 'Pixels', 15, 'Plane', 'coronal', 'Smoothing', 2)

%% 3. Plot injections
%% a. 2D, region by region
for iRegion = 1:numel(sourceRegions)
    bsv.plot(proj, sourceRegions{iRegion})
end

%% b. 3D, all regions (needs YAHT on the path)
bsv.plot3D(proj, targetRegion)

%% 4. One row per group of source regions
grouped = bsv.load(sourceRegions, 'Groups', [1, 2, 2, 3, 3, 3, 3, 3]);
bsv.plot(grouped, targetRegion)

%% 5. Threshold: keep the top 10% of pixels
bsv.threshold(proj, targetRegion, 90, 'Method', 'percentile')

%% 6. Connectivity matrix heatmap
% Load data for each source region separately
sourceRegionsMatrix = {'VISp', 'VISl', 'VISam', 'VISpm'};
targetRegions = {'CP', 'ACB', 'SNr'};

projectionData = struct();
for iSrc = 1:numel(sourceRegionsMatrix)
    src = sourceRegionsMatrix{iSrc};
    srcProj = bsv.load(src);
    projectionData.(src) = srcProj.data;
end

% Create the connectivity matrix heatmap
[connectivityMatrix, figMatrix] = bsv.plotConnectivityMatrix(projectionData, ...
    proj.atlasPath, targetRegions, ...
    'metric', 'mean', ...
    'annotate', true, ...
    'title', 'Visual Areas to Subcortical Targets');

%% 7. Gene expression (Allen ISH)
% Prox1, a marker of dentate gyrus granule cells
expr = bsv.loadExpression('Prox1');
bsv.plotExpressionSlices(expr, 'DG', 'Slices', 6, 'Margin', 500)   % the 200 um expression grid
bsv.plotExpression(expr, 'DG')                                     % grid masked to the region, like bsv.plot
