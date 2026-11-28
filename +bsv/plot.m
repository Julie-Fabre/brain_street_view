function [projArray, projCoords] = plot(proj, target, varargin)
% plot - Plot 2D projection density slices through a target region.
%
%   proj = bsv.load({'VISp', 'VISl'});
%   bsv.plot(proj, 'CP')
%   bsv.plot(proj, 'CP', 'Plane', 'sagittal', 'Slices', 6)
%
% Inputs:
%   proj   - projection data from bsv.load
%   target - target region acronym, e.g. 'CP'. A cell array, e.g.
%            {'CP', 'ACB'}, makes one figure per region and returns cell
%            arrays with one entry per region.
%
% Name-value arguments:
%   'Slices'           - number of evenly spaced slices (default 10)
%   'Pixels'           - number of bins per axis in each slice (default 15)
%   'Plane'            - 'coronal' (default) or 'sagittal'
%   'Smoothing'        - Gaussian smoothing sigma in pixels, 0 for none (default 2)
%   'CustomSlices'     - specific ARA slice levels instead of evenly spaced ones
%   'SliceAveraging'   - slices averaged on each side of a custom slice (default 0)
%   'NormalizeByGroup' - scale each group (row) to its own maximum (default false)
%
% Outputs: as returned by bsv.plotConnectivity.

p = inputParser;
addParameter(p, 'Slices', 10);
addParameter(p, 'Pixels', 15);
addParameter(p, 'Plane', 'coronal');
addParameter(p, 'Smoothing', 2);
addParameter(p, 'CustomSlices', []);
addParameter(p, 'SliceAveraging', 0);
addParameter(p, 'NormalizeByGroup', false);
parse(p, varargin{:});
opt = p.Results;

if iscell(target) && numel(target) > 1
    projArray = cell(1, numel(target));
    projCoords = cell(1, numel(target));
    for iTarget = 1:numel(target)
        [projArray{iTarget}, projCoords{iTarget}] = bsv.plot(proj, target{iTarget}, varargin{:});
    end
    return
elseif iscell(target)
    target = target{1};
end

if isempty(proj.groups)
    inputRegions = [];
else
    inputRegions = proj.source;
end

[projArray, projCoords] = bsv.plotConnectivity(proj.data, proj.atlasPath, char(target), ...
    opt.Slices, opt.Pixels, opt.Plane, true, opt.Smoothing, 'global', [], proj.normalization, ...
    inputRegions, proj.groups, proj.regionInfo, opt.NormalizeByGroup, ...
    opt.CustomSlices, opt.SliceAveraging, proj.atlasType, proj.atlasResolution);
end
