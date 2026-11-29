function [exprArray, exprCoords] = plotExpression(expr, target, varargin)
% plotExpression - Plot 2D gene expression slices through a target region, one row per gene.
%
%   expr = bsv.loadExpression({'Drd1', 'Drd2'});
%   bsv.plotExpression(expr, 'CP')
%   bsv.plotExpression(expr, 'CP', 'Plane', 'sagittal', 'Slices', 6)
%
% Takes the same options as bsv.plot, so the slices line up with a
% projection plot of the same region.
%
% Inputs:
%   expr   - expression data from bsv.loadExpression
%   target - target region acronym, e.g. 'CP'. A cell array, e.g.
%            {'CP', 'ACB'}, makes one figure per region and returns cell
%            arrays with one entry per region.
%
% Name-value arguments:
%   'Slices'          - number of evenly spaced slices (default 10)
%   'Pixels'          - number of bins per axis in each slice (default 15)
%   'Plane'           - 'coronal' (default) or 'sagittal'
%   'Smoothing'       - Gaussian smoothing sigma in pixels, 0 for none (default 2)
%   'CustomSlices'    - specific ARA slice levels instead of evenly spaced ones
%   'SliceAveraging'  - slices averaged on each side of a custom slice (default 0)
%   'NormalizeByGene' - scale each gene (row) to its own maximum (default
%                       true), since expression levels are not comparable
%                       across ISH probes
%
% Outputs: as returned by bsv.plotConnectivity.

p = inputParser;
addParameter(p, 'Slices', 10);
addParameter(p, 'Pixels', 15);
addParameter(p, 'Plane', 'coronal');
addParameter(p, 'Smoothing', 2);
addParameter(p, 'CustomSlices', []);
addParameter(p, 'SliceAveraging', 0);
addParameter(p, 'NormalizeByGene', true);
parse(p, varargin{:});
opt = p.Results;

if iscell(target) && numel(target) > 1
    exprArray = cell(1, numel(target));
    exprCoords = cell(1, numel(target));
    for iTarget = 1:numel(target)
        [exprArray{iTarget}, exprCoords{iTarget}] = bsv.plotExpression(expr, target{iTarget}, varargin{:});
    end
    return
elseif iscell(target)
    target = target{1};
end

if strcmpi(expr.atlasType, 'allen2011')
    bsv.ensureAllen2011Atlas(expr.atlasPath, expr.atlasResolution);
end
[exprArray, exprCoords] = bsv.plotConnectivity(expr.data, expr.atlasPath, char(target), ...
    opt.Slices, opt.Pixels, opt.Plane, true, opt.Smoothing, 'global', [], ['ISH ', expr.metric], ...
    expr.genes, 1:numel(expr.genes), [], opt.NormalizeByGene, ...
    opt.CustomSlices, opt.SliceAveraging, expr.atlasType, expr.atlasResolution, 'mean');
end
