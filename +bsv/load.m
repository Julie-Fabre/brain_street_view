function proj = load(source, varargin)
% load - Find experiments and load their projection data in one step.
%
%   bsv.setPaths('Atlas', atlasPath, 'Cache', cachePath)   % once
%   proj = bsv.load({'VISp', 'VISl'});
%   bsv.plot(proj, 'CP')
%   bsv.plot3D(proj, 'CP')
%   bsv.threshold(proj, 'CP', 90)
%
% proj remembers the atlas, the normalization and the source-region
% grouping, so none of these has to be passed again. The lower-level
% functions (bsv.fetchConnectivityData, bsv.plotConnectivity, ...) remain
% available and unchanged.
%
% Input:
%   source - injection (source) region acronym(s): 'VISp' or {'VISp', 'VISl'}.
%            May be omitted or empty when 'ExperimentIDs' is given.
%
% Name-value arguments:
%   'ExperimentIDs'  - use exactly these experiments instead of searching
%   'Groups'         - group number of each source region; each group becomes
%                      one plot row (e.g. [1 1 2] pools the first two regions)
%   'Separate'       - true for one group (row) per source region
%   'GroupBy'        - group by injection coordinate instead: 'AP', 'ML' or 'DV'
%   'GroupBins'      - number of levels for 'GroupBy' (default 5)
%   'Normalization'  - 'injectionVolume' (default; 'injectionIntensity' is an
%                      alias) or 'none'
%   'SubtractOtherHemisphere' - subtract contralateral signal (default false)
%   'MouseLine'      - restrict the search to one transgenic line ('' = all)
%   'PrimaryInjection' - only primary injection sites (default true)
%   'LoadAll'        - also keep per-experiment volumes in proj.individual
%   'Reload'         - re-download even if cached
%   'Atlas', 'Cache' - override the folders set with bsv.setPaths
%   'AtlasType', 'AtlasResolution' - default 'allen', 10
%
% Output:
%   proj - struct with fields data (AP x DV x ML x groups), injectionSummary,
%          individual, regionInfo, experimentIDs, source, groups,
%          normalization, atlasPath, atlasType, atlasResolution, cachePath

if nargin < 1
    source = {};
elseif (ischar(source) || isstring(source)) && isscalar(string(source)) && ...
        mod(numel(varargin), 2) == 1
    % bsv.load('ExperimentIDs', ids) - first argument is an option name
    varargin = [{source}, varargin];
    source = {};
end
if isempty(source)
    source = {};
end
source = reshape(cellstr(source), 1, []);

p = inputParser;
addParameter(p, 'ExperimentIDs', []);
addParameter(p, 'Groups', []);
addParameter(p, 'Separate', false);
addParameter(p, 'GroupBy', '');
addParameter(p, 'GroupBins', 5);
addParameter(p, 'Normalization', 'injectionVolume');
addParameter(p, 'SubtractOtherHemisphere', false);
addParameter(p, 'MouseLine', '');
addParameter(p, 'PrimaryInjection', true);
addParameter(p, 'LoadAll', false);
addParameter(p, 'Reload', false);
addParameter(p, 'Atlas', '');
addParameter(p, 'Cache', '');
addParameter(p, 'AtlasType', 'allen');
addParameter(p, 'AtlasResolution', 10);
parse(p, varargin{:});
opt = p.Results;

% paths: explicit argument, else bsv.setPaths, else environment variable
paths = bsv.setPaths();
atlasPath = char(opt.Atlas);
if isempty(atlasPath)
    atlasPath = paths.atlas;
end
if isempty(atlasPath)
    error('bsv:noAtlasPath', ['No atlas path set. Call bsv.setPaths(''Atlas'', ''/path/to/allenCCF'') ', ...
        'once, or pass ''Atlas'', ... to bsv.load.']);
end
cachePath = char(opt.Cache);
if isempty(cachePath)
    cachePath = paths.cache;
end
if isempty(cachePath)
    error('bsv:noCachePath', ['No cache folder set. Call bsv.setPaths(''Cache'', ''/path/to/cache'') ', ...
        'once, or pass ''Cache'', ... to bsv.load.']);
end

normalization = char(opt.Normalization);
if ~ismember(normalization, {'none', 'injectionVolume', 'injectionIntensity'})
    error('bsv:invalidNormalization', ...
        'Normalization must be ''none'' or ''injectionVolume'' (alias ''injectionIntensity''), got ''%s''.', normalization);
end

% grouping by source region
groups = opt.Groups;
if ~isempty(groups) && opt.Separate
    error('bsv:invalidGrouping', 'Pass either ''Groups'' or ''Separate'', not both.');
end
if (~isempty(groups) || opt.Separate) && isempty(source)
    error('bsv:invalidGrouping', 'Grouping by region needs source regions.');
end
if opt.Separate
    groups = 1:numel(source);
end
if ~isempty(groups)
    if numel(groups) ~= numel(source)
        error('bsv:invalidGrouping', '''Groups'' has %d entries but there are %d source regions.', ...
            numel(groups), numel(source));
    end
    if ~isempty(opt.GroupBy)
        error('bsv:invalidGrouping', 'Pass either region groups or ''GroupBy'', not both.');
    end
    inputRegions = source;
else
    inputRegions = [];
end

% experiments
experimentIDs = opt.ExperimentIDs;
if isempty(experimentIDs)
    if isempty(source)
        error('bsv:noQuery', 'Pass source regions or ''ExperimentIDs''.');
    end
    experimentIDs = bsv.findConnectivityExperiments(source, char(opt.MouseLine), opt.PrimaryInjection);
    if isempty(experimentIDs)
        error('bsv:noExperiments', 'No experiments found for this query.');
    end
end
experimentIDs = reshape(experimentIDs, 1, []);

[data, injectionSummary, individual, regionInfo] = bsv.fetchConnectivityData( ...
    experimentIDs, cachePath, '', normalization, opt.SubtractOtherHemisphere, ...
    char(opt.GroupBy), atlasPath, opt.LoadAll, inputRegions, groups, true, opt.Reload, ...
    opt.AtlasType, opt.AtlasResolution, opt.GroupBins);

proj = struct();
proj.data = data;
proj.injectionSummary = injectionSummary;
proj.individual = individual;
proj.regionInfo = regionInfo;
proj.experimentIDs = experimentIDs;
proj.source = source;
proj.groups = groups;
proj.normalization = normalization;
proj.atlasPath = atlasPath;
proj.atlasType = opt.AtlasType;
proj.atlasResolution = opt.AtlasResolution;
proj.cachePath = cachePath;
end
