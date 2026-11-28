function experimentIDs = findConnectivityExperiments(regions, mouseLine, primaryInjection)

%% sanitize inputs
if nargin < 2
    mouseLine = '';
end

if nargin < 3 || isempty(primaryInjection)
    primaryInjection = true;
end

experimentIDs = [];

for iRegion = 1:size(regions,2)

    %% build the query URL
    baseURL = 'http://api.brain-map.org/api/v2/data/query.json?criteria=service::mouse_connectivity_injection_structure';

    % add region of interest
    baseURL = [baseURL, '[injection_structures$eq', regions{iRegion}, ']'];

    % mouse line
    if ~isempty(mouseLine)
        baseURL = [baseURL, '[transgenic_lines$eq', mouseLine, ']'];
    end

    % primary structure or not
    if primaryInjection
        primary = 'true';
    else
        primary = 'false';
    end
    fullURL = [baseURL, '[primary_structure_only$eq', primary, ']'];

    %Get data from Allen. The service intermittently answers with an error
    %for valid queries, so try a few times before giving up on a region.
    result = [];
    lastError = '';
    for iAttempt = 1:3
        try
            result = webread(fullURL);
            if isstruct(result) && isfield(result, 'success') && result.success
                break;
            end
            lastError = char(string(result.msg));
            result = [];
        catch ME
            lastError = ME.message;
            result = [];
        end
        if iAttempt < 3
            pause(1);
        end
    end
    if isempty(result)
        warning('bsv:allenQueryFailed', ...
            'Allen API query failed for region %s after 3 attempts, so its experiments are NOT included: %s', ...
            regions{iRegion}, lastError);
        continue;
    end

    %% get the experiment IDs
    %experimentIDs = [experimentIDs, ones(1, length(result.msg))];
    for iID = 1:length(result.msg)
        if isfield(result.msg, 'id')
            experimentIDs = [experimentIDs, result.msg(iID).id];
        else
            %fprintf('Query empty!\n');
        end
    end
    fprintf('Found %d experiments in %s \n', length(result.msg), regions{iRegion})
end
end