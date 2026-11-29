function ensureAllen2011Atlas(atlasPath, atlasResolution)
% ensureAllen2011Atlas - Make sure the 2011 Allen Reference Atlas files are in atlasPath.
%
% The 2011 (Nissl-based) Allen Reference Atlas is the one the Allen ISH gene
% expression data are registered to. It shares the CCFv3 coordinate frame.
% On first use the annotation is downloaded from the Allen Institute (5 MB at
% 25 um) and saved in the format the plotting functions read:
% allen2011_annotation_<res>um.npy (AP x DV x ML, row numbers of
% structure_tree_safe_2017.csv, whose structure ids the 2011 atlas shares).
%
% Inputs:
%   atlasPath       - atlas folder (must contain structure_tree_safe_2017.csv)
%   atlasResolution - 25 (default), 50 or 100 um

if nargin < 2 || isempty(atlasResolution)
    atlasResolution = 25;
end
if ~ismember(atlasResolution, [25, 50, 100])
    error('bsv:invalidResolution', 'The 2011 Allen atlas is available at 25, 50 and 100 um, got %g.', atlasResolution);
end
annotationPath = fullfile(atlasPath, sprintf('allen2011_annotation_%dum.npy', atlasResolution));
if exist(annotationPath, 'file')
    return
end

% structure ids are shared with the CCFv3 structure tree
ccfTree = fullfile(atlasPath, 'structure_tree_safe_2017.csv');
if ~exist(ccfTree, 'file')
    error('bsv:noStructureTree', 'structure_tree_safe_2017.csv not found in %s.', atlasPath);
end
st = loadStructureTree(ccfTree);

fprintf('Downloading the 2011 Allen Reference Atlas annotation (%d um)...\n', atlasResolution);
tmpDir = tempname;
mkdir(tmpDir);
cleanup = onCleanup(@() rmdir(tmpDir, 's'));
nrrdFile = fullfile(tmpDir, 'annotation.nrrd');
websave(nrrdFile, sprintf(['https://download.alleninstitute.org/informatics-archive/current-release/', ...
    'mouse_ccf/annotation/mouse_2011/annotation_%d.nrrd'], atlasResolution));

% minimal NRRD reader: text header, blank line, then (gzip-compressed) data
fid = fopen(nrrdFile, 'r');
bytes = fread(fid, inf, 'uint8=>uint8')';
fclose(fid);
headerEnd = strfind(char(bytes(1:min(end, 10000))), [newline, newline]);
header = char(bytes(1:headerEnd(1)));
sizes = sscanf(regexp(header, '(?<=sizes: )[^\n]*', 'match', 'once'), '%d')';
dataType = strtrim(regexp(header, '(?<=type: )[^\n]*', 'match', 'once'));
encoding = strtrim(regexp(header, '(?<=encoding: )[^\n]*', 'match', 'once'));
if ~ismember(dataType, {'unsigned int', 'uint32', 'uint32_t'})
    error('bsv:unsupportedNrrd', 'Unexpected NRRD data type ''%s''.', dataType);
end
dataFile = fullfile(tmpDir, 'annotation.raw');
if ismember(encoding, {'gzip', 'gz'})
    fid = fopen([dataFile, '.gz'], 'w');
    fwrite(fid, bytes(headerEnd(1)+2:end), 'uint8');
    fclose(fid);
    gunzip([dataFile, '.gz']);
else
    fid = fopen(dataFile, 'w');
    fwrite(fid, bytes(headerEnd(1)+2:end), 'uint8');
    fclose(fid);
end
fid = fopen(dataFile, 'r', 'l');
annotation = reshape(fread(fid, prod(sizes), 'uint32=>double'), sizes);
fclose(fid);

% structure ids -> row number in the structure tree (1 = root / outside the brain)
[found, row] = ismember(annotation, double(st.id));
byIndex = ones(size(annotation), 'uint16');
byIndex(found) = uint16(row(found));

writeNPY(byIndex, annotationPath);
end
