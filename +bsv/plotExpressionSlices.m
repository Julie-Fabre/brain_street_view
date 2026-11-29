function [exprArray, sliceAP] = plotExpressionSlices(expr, regions, varargin)
% plotExpressionSlices - Plot whole coronal slices of gene expression spanning several regions.
%
%   expr = bsv.loadExpression('Th');
%   bsv.plotExpressionSlices(expr, {'SNc', 'VTA'}, 'Margin', 1000)   % midbrain dopamine nuclei
%
% Unlike bsv.plotExpression, the slices are not masked to one region: they
% run from the anterior end of the most anterior region to the posterior end
% of the most posterior one, with every region outlined. One row per gene.
%
% Inputs:
%   expr    - expression data from bsv.loadExpression
%   regions - region acronym(s) to span and outline, e.g. {'CP', 'SNc'}
%
% Name-value arguments:
%   'Slices'          - number of evenly spaced coronal slices (default 8)
%   'Smoothing'       - Gaussian smoothing sigma in 100 um voxels, 0 for none (default 0)
%   'NormalizeByGene' - scale each gene (row) to its own maximum (default true)
%   'Margin'          - zoom in on the regions, keeping this margin (um)
%                       around them. Default []: show the whole hemisphere.
%
% Outputs:
%   exprArray - expression in each slice, hemispheres averaged
%               (DV x ML x genes x slices, 100 um voxels, NaN outside the brain)
%   sliceAP   - AP position of each slice, in um

p = inputParser;
addParameter(p, 'Slices', 8);
addParameter(p, 'Smoothing', 0);
addParameter(p, 'NormalizeByGene', true);
addParameter(p, 'Margin', []);
parse(p, varargin{:});
opt = p.Results;
regions = reshape(cellstr(regions), 1, []);
nSlices = opt.Slices;

%% load atlas
if strcmpi(expr.atlasType, 'allen2011')
    bsv.ensureAllen2011Atlas(expr.atlasPath, expr.atlasResolution);
    annotationFile = sprintf('allen2011_annotation_%dum.npy', expr.atlasResolution);
    structureFile = 'structure_tree_safe_2017.csv';
elseif strcmpi(expr.atlasType, 'allen') && expr.atlasResolution == 10
    annotationFile = 'annotation_volume_10um_by_index.npy';
    structureFile = 'structure_tree_safe_2017.csv';
else
    error('bsv:unsupportedAtlas', 'plotExpressionSlices supports the 2011 Allen atlas and the 10 um CCFv3 atlas.');
end
av = readNPY(fullfile(expr.atlasPath, annotationFile));
st = loadStructureTree(fullfile(expr.atlasPath, structureFile));
perGrid = round(100/expr.atlasResolution); % atlas voxels per 100 um voxel
halfML = floor(size(av, 3)/2);
nDV = size(expr.data, 2);
nHalf = floor(size(expr.data, 3)/2);

%% regions: atlas indices, colours and AP extent
coarse = av(1:perGrid:end, 1:perGrid:end, 1:perGrid:halfML);
regionIdx = cell(1, numel(regions));
regionColor = zeros(numel(regions), 3);
apExtent = zeros(numel(regions), 2);
for iRegion = 1:numel(regions)
    idx = find(startsWith(st.acronym, regions{iRegion}));
    if isempty(idx)
        error('bsv:unknownRegion', 'No atlas structure found for region ''%s''.', regions{iRegion});
    end
    inRegion = ismember(coarse, idx);
    ap = find(any(any(inRegion, 2), 3));
    if isempty(ap)
        error('bsv:emptyRegion', 'Region ''%s'' has no voxels in the atlas.', regions{iRegion});
    end
    regionIdx{iRegion} = idx;
    regionColor(iRegion, :) = hex2dec(reshape(st.color_hex_triplet{idx(1)}, 2, [])')' ./ 255;
    apExtent(iRegion, :) = [min(ap), max(ap)];
    dv = find(any(any(inRegion, 1), 3));
    ml = find(any(any(inRegion, 1), 2));
    bounds(iRegion, :) = [min(dv) - 1, max(dv), min(ml) - 1, max(ml)]; %#ok<AGROW> % 100 um voxel edges
end
bounds = [min(bounds(:, 1)), max(bounds(:, 2)), min(bounds(:, 3)), max(bounds(:, 4))];
% regions that share (nearly) the same atlas colour get distinct ones
tooClose = false;
for iRegion = 1:numel(regions)
    for jRegion = iRegion + 1:numel(regions)
        tooClose = tooClose || max(abs(regionColor(iRegion, :)-regionColor(jRegion, :))) < 0.15;
    end
end
if tooClose
    palette = [0.84, 0.15, 0.16; 0.12, 0.47, 0.71; 0.17, 0.63, 0.17; 1.0, 0.5, 0.05];
    regionColor = palette(mod(0:numel(regions)-1, size(palette, 1))+1, :);
end
edges = linspace(min(apExtent(:, 1)) - 1, max(apExtent(:, 2)), nSlices+1); % 0-based 100 um voxels
sliceGrid = round((edges(1:end-1) + edges(2:end))/2); % 0-based
sliceGrid = min(max(sliceGrid, 0), size(expr.data, 1)-1);

%% hemisphere-averaged expression, left hemisphere
both = mean(cat(5, expr.data(:, :, 1:nHalf, :), expr.data(:, :, end:-1:end-nHalf+1, :)), 5, 'omitnan');

nGenes = numel(expr.genes);
exprArray = nan(nDV, nHalf, nGenes, nSlices);
atlasSlices = cell(1, nSlices);
for iSlice = 1:nSlices
    atlasAP = min(sliceGrid(iSlice)*perGrid+floor(perGrid/2)+1, size(av, 1));
    atlasSlices{iSlice} = squeeze(av(atlasAP, :, 1:halfML));
    inBrain = atlasSlices{iSlice}(floor(perGrid/2)+1:perGrid:end, floor(perGrid/2)+1:perGrid:end) > 1;
    inBrain = inBrain(1:nDV, 1:nHalf);
    for iGene = 1:nGenes
        thisPlane = squeeze(both(sliceGrid(iSlice)+1, :, :, iGene));
        if opt.Smoothing > 0
            thisPlane(isnan(thisPlane)) = 0;
            thisPlane = imgaussfilt(thisPlane, opt.Smoothing, 'FilterDomain', 'spatial');
        end
        thisPlane(~inBrain) = NaN;
        exprArray(:, :, iGene, iSlice) = thisPlane;
    end
end
if opt.NormalizeByGene
    geneMax = max(exprArray, [], [1, 2, 4], 'omitnan');
    geneMax(~(geneMax > 0)) = 1;
    exprArray = exprArray ./ geneMax;
end
colorMax = max(exprArray(:), [], 'omitnan');
if isempty(colorMax) || ~(colorMax > 0)
    colorMax = 1;
end

%% plot
figure('Name', 'Gene expression', 'Color', 'w');
xData = [perGrid/2, nHalf*perGrid-perGrid/2];
yData = [perGrid/2, nDV*perGrid-perGrid/2];
if isempty(opt.Margin)
    xLimits = [0, nHalf*perGrid];
    yLimits = [0, nDV*perGrid];
else
    pad = opt.Margin/expr.atlasResolution;
    xLimits = [max(bounds(3)*perGrid-pad, 0), min(bounds(4)*perGrid+pad, nHalf*perGrid)];
    yLimits = [max(bounds(1)*perGrid-pad, 0), min(bounds(2)*perGrid+pad, nDV*perGrid)];
end
barLength = 1000/expr.atlasResolution;
barLabel = '1 mm';
if diff(xLimits) < 3*barLength
    barLength = barLength/2;
    barLabel = '0.5 mm';
end
for iSlice = 1:nSlices
    for iGene = 1:nGenes
        ax = subplot(nGenes, nSlices, (iGene-1)*nSlices+iSlice);
        hold(ax, 'on');
        thisImage = exprArray(:, :, iGene, iSlice);
        im = imagesc(ax, xData, yData, thisImage);
        set(im, 'AlphaData', ~isnan(thisImage));
        colormap(ax, flipud(gray(256)));
        clim(ax, [0, colorMax]);
        contour(ax, double(atlasSlices{iSlice} > 1), [0.5, 0.5], 'Color', [0.6, 0.6, 0.6], 'LineWidth', 0.75);
        for iRegion = 1:numel(regions)
            regionMask = ismember(atlasSlices{iSlice}, regionIdx{iRegion});
            if any(regionMask(:))
                contour(ax, double(regionMask), [0.5, 0.5], 'Color', regionColor(iRegion, :), 'LineWidth', 2);
            end
        end
        set(ax, 'YDir', 'reverse');
        axis(ax, 'image');
        axis(ax, 'off');
        xlim(ax, xLimits);
        ylim(ax, yLimits);
        if iGene == 1
            if iSlice == 1
                title(ax, ['ARA level (cor.): ', num2str(sliceGrid(iSlice))], 'Visible', 'on');
            else
                title(ax, num2str(sliceGrid(iSlice)), 'Visible', 'on');
            end
        end
        if iSlice == 1
            text(ax, xLimits(1)-0.05*diff(xLimits), mean(yLimits), expr.genes{iGene}, 'FontWeight', 'bold', ...
                'FontSize', 14, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Rotation', 90);
        end
        if iSlice == 1 && iGene == nGenes % scale bar
            plot(ax, xLimits(1)+0.05*diff(xLimits)+[0, barLength], (yLimits(1) + 0.97*diff(yLimits))*[1, 1], 'k', 'LineWidth', 2);
            text(ax, xLimits(1)+0.05*diff(xLimits)+barLength/2, yLimits(1)+0.95*diff(yLimits), barLabel, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9);
        end
        if iSlice == nSlices && iGene == nGenes % region legend
            for iRegion = 1:numel(regions)
                text(ax, xLimits(2)+0.02*diff(xLimits), yLimits(2)-0.12*diff(yLimits)*(numel(regions) - iRegion), regions{iRegion}, ...
                    'Color', regionColor(iRegion, :), 'FontWeight', 'bold', 'FontSize', 12, ...
                    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
            end
        end
    end
end

sliceAP = sliceGrid * 100;
end
