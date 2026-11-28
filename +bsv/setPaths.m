function paths = setPaths(varargin)
% setPaths - Set (or get) the default atlas and cache folders, once.
%
%   bsv.setPaths('Atlas', '/path/to/allenCCF', 'Cache', '/path/to/cache')
%   paths = bsv.setPaths()   % returns the folders currently in effect
%
% The folders are stored as MATLAB preferences, so they are remembered
% across sessions and bsv.load / bsv.plot do not need them passed again.
% When a folder has not been set, the environment variables BSV_ATLAS_PATH
% and BSV_CACHE_PATH are used instead.
%
% Name-value arguments:
%   'Atlas' - Allen CCF atlas directory
%   'Cache' - directory where downloaded experiments are cached
%
% Output:
%   paths - struct with fields .atlas and .cache ('' when not set)

p = inputParser;
addParameter(p, 'Atlas', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'Cache', '', @(x) ischar(x) || isstring(x));
parse(p, varargin{:});

if ~isempty(char(p.Results.Atlas))
    setpref('bsv', 'atlasPath', char(p.Results.Atlas));
end
if ~isempty(char(p.Results.Cache))
    setpref('bsv', 'cachePath', char(p.Results.Cache));
end

paths.atlas = getpref('bsv', 'atlasPath', '');
if isempty(paths.atlas)
    paths.atlas = getenv('BSV_ATLAS_PATH');
end
paths.cache = getpref('bsv', 'cachePath', '');
if isempty(paths.cache)
    paths.cache = getenv('BSV_CACHE_PATH');
end
end
