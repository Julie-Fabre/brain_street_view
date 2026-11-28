function [projArray, projCoords] = threshold(proj, target, thresholdValue, varargin)
% threshold - Threshold the projection density in a target region and plot it.
%
%   proj = bsv.load({'VISp', 'VISl'});
%   bsv.threshold(proj, 'CP', 90)                        % 90th percentile
%   bsv.threshold(proj, 'CP', 0.2, 'Method', 'relative')
%
% Inputs:
%   proj           - projection data from bsv.load
%   target         - target region acronym, e.g. 'CP'
%   thresholdValue - threshold, interpreted according to 'Method'
%
% Name-value arguments:
%   'Method'        - 'percentile' (default, 0-100), 'absolute', 'zscore' or 'relative'
%   'Normalization' - extra normalization before thresholding: 'none' (default),
%                     'region', 'zscore' or 'robust'
%   'Slices'        - number of slices (default 10)
%   'Pixels'        - number of bins per axis in each slice (default 15)
%   'Plane'         - 'coronal' (default) or 'sagittal'
%   'Smoothing'     - Gaussian smoothing sigma in pixels (default 2)
%
% Outputs: as returned by bsv.thresholdConnectivity.

p = inputParser;
addParameter(p, 'Method', 'percentile');
addParameter(p, 'Normalization', 'none');
addParameter(p, 'Slices', 10);
addParameter(p, 'Pixels', 15);
addParameter(p, 'Plane', 'coronal');
addParameter(p, 'Smoothing', 2);
parse(p, varargin{:});
opt = p.Results;

[projArray, projCoords] = bsv.thresholdConnectivity(proj.data, proj.atlasPath, char(target), ...
    opt.Slices, opt.Pixels, opt.Plane, true, opt.Smoothing, 'global', [], ...
    thresholdValue, opt.Method, opt.Normalization, proj.normalization, ...
    proj.atlasType, proj.atlasResolution);
end
