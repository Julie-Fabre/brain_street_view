function status = fetchExpressionImages(experimentID, saveFilePath, metric)
% fetchExpressionImages - Download the 200 um expression grid of one ISH experiment.
%
% Saves <metric>.raw (AP x DV x ML, 67 x 41 x 58, 200 um voxels) into
% saveFilePath; skipped if it is already there.
%
% Inputs:
%   experimentID - Allen ISH experiment ID
%   saveFilePath - folder to save into
%   metric       - 'energy' (default), 'density' or 'intensity'
%
% Output:
%   status - true on success, false on failure

if nargin < 3 || isempty(metric)
    metric = 'energy';
end
metric = char(metric);
if ~ismember(metric, {'energy', 'density', 'intensity'})
    error('bsv:invalidMetric', 'metric must be ''energy'', ''density'' or ''intensity'', got ''%s''.', metric);
end

if ~exist(saveFilePath, 'dir')
    mkdir(saveFilePath);
end
rawPath = fullfile(saveFilePath, [metric, '.raw']);
if exist(rawPath, 'file')
    status = true;
    return
end

tmpDir = tempname;
mkdir(tmpDir);
cleanup = onCleanup(@() rmdir(tmpDir, 's'));
try
    zipFile = fullfile(tmpDir, 'temp.zip');
    websave(zipFile, sprintf('http://api.brain-map.org/grid_data/download/%d?include=%s', experimentID, metric));
    unzip(zipFile, tmpDir);
    movefile(fullfile(tmpDir, [metric, '.raw']), rawPath);
catch ME
    warning('bsv:expressionDownloadFailed', ...
        'Failed to download expression data for experiment %d: %s', experimentID, ME.message);
end
status = exist(rawPath, 'file') == 2;
end
