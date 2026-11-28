%% Striatum subregion analysis example
% Analyze projection intensity per CP and NAc subregion using the Allen v2 atlas.

%% Parameters
% local folders - update these to match your setup (bsv.setPaths is
% remembered across MATLAB sessions)
bsv.setPaths('Atlas', '/path/to/allenCCF', 'Cache', '/path/to/AllenQueries');
allenAtlasPath_v2 = '/path/to/allenCCF_v2'; % Allen v2 atlas, downloaded manually

sourceRegions = {'VISp', 'VISl', 'VISal', 'VISam', 'VISpl', 'VISpm', 'VISli', 'VISpor'};
targetRegion = 'CP';

%% 1. Load data and plot projections to CP
proj = bsv.load(sourceRegions);

[projectionMatrix_array, projectionMatrixCoordinates_ARA] = bsv.plot(proj, targetRegion);

%% 2. CP and NAc subregion analysis
[subregionResults, globalResults] = bsv.analyzeCPSubregions(projectionMatrix_array, ...
    projectionMatrixCoordinates_ARA, allenAtlasPath_v2);

%% 3. Export results to CSV
csvPath = fullfile(proj.cachePath, 'cp_subregion_analysis.csv');
[subregionResults, globalResults] = bsv.analyzeCPSubregions(projectionMatrix_array, ...
    projectionMatrixCoordinates_ARA, allenAtlasPath_v2, [], sourceRegions, [], csvPath);
fprintf('Results saved to: %s\n', csvPath);
