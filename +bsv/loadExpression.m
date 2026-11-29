function expr = loadExpression(genes, varargin)
% loadExpression - Find ISH experiments for some genes and load their expression.
%
%   bsv.setPaths('Atlas', atlasPath, 'Cache', cachePath)   % once
%   expr = bsv.loadExpression({'Drd1', 'Drd2'});
%   bsv.plotExpression(expr, 'CP')     % one row per gene, same slices as bsv.plot(proj, 'CP')
%
% Gene expression comes from the Allen Mouse Brain Atlas in situ
% hybridization (ISH) data (Lein et al., Nature, 2007). The 200 um expression
% grids are upsampled to the 100 um projection grid, so expr.data has the
% same size and orientation as proj.data from bsv.load.
%
% The ISH data are not registered to CCFv3: they share its coordinate frame
% but are aligned to the earlier (2011, Nissl-based) Allen Reference Atlas.
% Expression plots therefore draw region outlines from the 2011 atlas by
% default ('Outlines', '2011'). Against CCFv3 (the projection data, or
% 'Outlines', 'ccfv3') there is no systematic offset, but region centroids
% differ by about 100 um (median) and region borders by 100-300 um, more
% where regions were redrawn in CCFv3 (e.g. primary motor and somatosensory
% cortex).
%
% Input:
%   genes - gene acronym(s): 'Drd1' or {'Drd1', 'Drd2'}
%
% Name-value arguments:
%   'Plane'  - only use 'coronal' or 'sagittal' ISH experiments (default: all)
%   'Metric' - 'energy' (default), 'density' or 'intensity'
%   'Reload' - re-download even if cached
%   'Atlas', 'Cache' - override the folders set with bsv.setPaths
%   'Outlines' - atlas the region outlines are drawn from. '2011' (default)
%              is the 2011 Allen Reference Atlas the ISH data are registered
%              to, so outlines match the expression; it is downloaded to the
%              atlas folder on first use (5 MB). 'ccfv3' uses the same CCFv3
%              outlines as the projection plots.
%
% Output:
%   expr - struct with fields data (AP x DV x ML x genes, NaN where there is
%          no data), genes, experiments (id, gene, plane), experimentIDs,
%          metric, atlasPath, atlasType, atlasResolution, cachePath

p = inputParser;
addParameter(p, 'Plane', '');
addParameter(p, 'Metric', 'energy');
addParameter(p, 'Reload', false);
addParameter(p, 'Atlas', '');
addParameter(p, 'Cache', '');
addParameter(p, 'Outlines', '2011');
parse(p, varargin{:});
opt = p.Results;

metric = char(opt.Metric);
switch lower(char(string(opt.Outlines)))
    case '2011'
        atlasType = 'allen2011';
        atlasResolution = 25;
    case 'ccfv3'
        atlasType = 'allen';
        atlasResolution = 10;
    otherwise
        error('bsv:invalidOutlines', 'Outlines must be ''2011'' or ''ccfv3'', got ''%s''.', char(string(opt.Outlines)));
end
if ~ismember(metric, {'energy', 'density', 'intensity'})
    error('bsv:invalidMetric', 'Metric must be ''energy'', ''density'' or ''intensity'', got ''%s''.', metric);
end

% paths: explicit argument, else bsv.setPaths, else environment variable
paths = bsv.setPaths();
atlasPath = char(opt.Atlas);
if isempty(atlasPath)
    atlasPath = paths.atlas;
end
if isempty(atlasPath)
    error('bsv:noAtlasPath', ['No atlas path set. Call bsv.setPaths(''Atlas'', ''/path/to/allenCCF'') ', ...
        'once, or pass ''Atlas'', ... to bsv.loadExpression.']);
end
cachePath = char(opt.Cache);
if isempty(cachePath)
    cachePath = paths.cache;
end
if isempty(cachePath)
    error('bsv:noCachePath', ['No cache folder set. Call bsv.setPaths(''Cache'', ''/path/to/cache'') ', ...
        'once, or pass ''Cache'', ... to bsv.loadExpression.']);
end

experiments = bsv.findExpressionExperiments(genes, char(opt.Plane));
if isempty(experiments)
    error('bsv:noExperiments', 'No ISH experiments found for: %s', strjoin(cellstr(genes), ', '));
end
[data, loadedGenes, loaded] = bsv.fetchExpressionData(experiments, cachePath, metric, opt.Reload);
if isempty(loaded)
    error('bsv:noExpressionData', 'No ISH expression data could be downloaded.');
end

expr = struct();
expr.data = data;
expr.genes = loadedGenes;
expr.experiments = loaded;
expr.experimentIDs = [loaded.id];
expr.metric = metric;
expr.atlasPath = atlasPath;
expr.atlasType = atlasType;
expr.atlasResolution = atlasResolution;
expr.cachePath = cachePath;
end
