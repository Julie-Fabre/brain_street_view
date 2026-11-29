function experiments = findExpressionExperiments(genes, plane)
% findExpressionExperiments - Query the Allen API for ISH experiments by gene.
%
%   experiments = bsv.findExpressionExperiments({'Drd1', 'Drd2'});
%   experiments = bsv.findExpressionExperiments('Drd1', 'coronal');
%
% Inputs:
%   genes - gene acronym(s), e.g. 'Drd1' or {'Drd1', 'Drd2'} (case-sensitive,
%           as on mouse.brain-map.org)
%   plane - (optional) 'coronal' or 'sagittal' to keep only experiments cut
%           in that plane. Default: both. Coronal experiments cover both
%           hemispheres but exist for ~4000 genes only; sagittal experiments
%           exist for ~20000 genes and cover one hemisphere.
%
% Output:
%   experiments - struct array with fields id, gene and plane, ordered like
%                 genes

if nargin < 2 || isempty(plane)
    plane = '';
end
plane = char(plane);
if ~ismember(plane, {'', 'coronal', 'sagittal'})
    error('bsv:invalidPlane', 'plane must be ''coronal'', ''sagittal'' or empty, got ''%s''.', plane);
end
genes = reshape(cellstr(genes), 1, []);
experiments = struct('id', {}, 'gene', {}, 'plane', {});
if isempty(genes)
    return
end

geneList = strjoin(cellfun(@(g) ['''', g, ''''], genes, 'UniformOutput', false), ',');
criteria = ['model::SectionDataSet,rma::criteria,[failed$eqfalse],', ...
    'products[id$eq1],', ... % 1 = Allen "Mouse Brain" ISH product
    'genes[acronym$in', geneList, ']'];
if ~isempty(plane)
    criteria = [criteria, ',plane_of_section[name$eq''', plane, ''']'];
end
criteria = [criteria, ',rma::include,genes,plane_of_section,rma::options[num_rows$eqall]'];

result = [];
lastError = '';
for iAttempt = 1:3
    try
        result = webread('http://api.brain-map.org/api/v2/data/query.json', 'criteria', criteria);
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
    error('bsv:allenQueryFailed', 'Allen API query for ISH experiments failed: %s', lastError);
end

msg = result.msg;
if isstruct(msg)
    msg = num2cell(msg);
end
for iExp = 1:numel(msg)
    entry = msg{iExp};
    acronyms = {};
    if isfield(entry, 'genes') && ~isempty(entry.genes)
        acronyms = arrayfun(@(g) char(g.acronym), entry.genes, 'UniformOutput', false);
    end
    match = acronyms(ismember(acronyms, genes));
    if ~isempty(match)
        gene = match{1};
    elseif ~isempty(acronyms)
        gene = acronyms{1};
    else
        gene = '';
    end
    thisPlane = '';
    if isfield(entry, 'plane_of_section') && ~isempty(entry.plane_of_section)
        thisPlane = char(entry.plane_of_section.name);
    end
    experiments(end+1) = struct('id', entry.id, 'gene', gene, 'plane', thisPlane); %#ok<AGROW>
end

% order like genes, then by plane, then by id
if ~isempty(experiments)
    [~, geneRank] = ismember({experiments.gene}, genes);
    geneRank(geneRank == 0) = numel(genes) + 1;
    [~, ~, planeRank] = unique({experiments.plane});
    [~, order] = sortrows([geneRank(:), planeRank(:), [experiments.id]']);
    experiments = experiments(order);
end

for iGene = 1:numel(genes)
    fprintf('Found %d ISH experiment(s) for %s\n', sum(strcmp({experiments.gene}, genes{iGene})), genes{iGene});
end
end
