function [data, genes, loaded] = fetchExpressionData(experiments, saveLocation, metric, reload)
% fetchExpressionData - Download ISH expression grids and average them per gene.
%
% Inputs:
%   experiments  - struct array from bsv.findExpressionExperiments
%   saveLocation - cache folder; grids go to <saveLocation>/expression/<id>/
%   metric       - 'energy' (default; expressing-pixel intensity summed per
%                  voxel area, the Allen standard), 'density' (fraction of
%                  expressing pixels) or 'intensity' (mean intensity of
%                  expressing pixels)
%   reload       - re-download even if cached (default false)
%
% Outputs:
%   data   - mean expression per gene on the projection grid
%            (AP x DV x ML x genes, 132 x 80 x 114 x n); NaN where no
%            experiment has data
%   genes  - gene of each volume along the last dimension
%   loaded - the experiments that were actually loaded

if nargin < 3 || isempty(metric)
    metric = 'energy';
end
if nargin < 4 || isempty(reload)
    reload = false;
end
metric = char(metric);

expressionGridSize = [67, 41, 58]; % AP x DV x ML, 200 um voxels
projectionGridSize = [132, 80, 114]; % AP x DV x ML, 100 um voxels

genes = unique({experiments.gene}, 'stable');
sums = zeros([projectionGridSize, numel(genes)]);
counts = zeros([projectionGridSize, numel(genes)]);
isLoaded = false(1, numel(experiments));

fprintf('Loading %d ISH experiments...\n', numel(experiments));
for iExp = 1:numel(experiments)
    saveDir = fullfile(saveLocation, 'expression', num2str(experiments(iExp).id));
    rawPath = fullfile(saveDir, [metric, '.raw']);
    if reload && exist(rawPath, 'file')
        delete(rawPath);
    end
    if ~bsv.fetchExpressionImages(experiments(iExp).id, saveDir, metric)
        continue
    end

    fid = fopen(rawPath, 'r', 'l');
    grid = reshape(fread(fid, prod(expressionGridSize), 'single=>double'), expressionGridSize);
    fclose(fid);
    grid(grid < 0) = NaN; % -1 marks voxels with no data (e.g. outside a sagittal series)

    % Upsample to the 100 um projection grid. Expression voxel i (0-based) is
    % centred on 200*i um (it spans 200*i +/- 100 um), so it maps to 100 um
    % voxels 2i-1 and 2i: drop the first upsampled voxel.
    grid = repelem(grid, 2, 2, 2);
    grid = grid(2:projectionGridSize(1)+1, 2:projectionGridSize(2)+1, 2:projectionGridSize(3)+1);

    iGene = find(strcmp(genes, experiments(iExp).gene));
    valid = ~isnan(grid);
    grid(~valid) = 0;
    sums(:, :, :, iGene) = sums(:, :, :, iGene) + grid;
    counts(:, :, :, iGene) = counts(:, :, :, iGene) + valid;
    isLoaded(iExp) = true;
end

data = sums ./ counts; % NaN where no experiment has data (0/0)
loaded = experiments(isLoaded);

keep = ismember(genes, {loaded.gene});
if ~all(keep)
    warning('bsv:noExpressionData', 'No expression data could be loaded for: %s', strjoin(genes(~keep), ', '));
end
data = data(:, :, :, keep);
genes = genes(keep);
end
