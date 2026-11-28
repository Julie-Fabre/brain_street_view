function plot3D(proj, target, varargin)
% plot3D - Show the injection sites and a target region in 3D.
%
%   proj = bsv.load({'VISp', 'VISl'});
%   bsv.plot3D(proj, 'CP')
%
% Inputs:
%   proj   - projection data from bsv.load
%   target - target region acronym, e.g. 'CP'
%
% Name-value arguments:
%   'PlotPatch' - draw the region as a solid surface (default true)

p = inputParser;
addParameter(p, 'PlotPatch', true);
parse(p, varargin{:});

bsv.plotConnectivity3D(proj.injectionSummary, proj.atlasPath, char(target), [], ...
    p.Results.PlotPatch, proj.atlasType, proj.atlasResolution);
end
