function destination=astro_output_path(requested,inputs)
% Fresh files only; protect accepted storage and active inputs before any save.
if nargin<2,inputs={};end
assert((ischar(requested) && (isrow(requested) || isempty(requested))) || ...
    (isstring(requested) && isscalar(requested) && ~ismissing(requested)),...
    'ASTRO:OutputPath','Output must be a text file path, or empty for memory only.');
requested=char(requested);if isempty(requested),destination='';return;end
assert(~isempty(strtrim(requested)),'ASTRO:OutputPath','Output cannot be whitespace.');
destination=astro_resolve_path(requested);
root=fileparts(mfilename('fullpath'));
protected=astro_resolve_path(fullfile(root,'benchmark','baseline'));
key=destination;if ispc,key=lower(key);protected=lower(protected);end
assert(~strcmp(key,protected) && ~startsWith(key,[protected filesep]),...
    'ASTRO:ProtectedBaseline','Output is inside accepted-reference storage.');
for k=1:numel(inputs)
    input=astro_resolve_path(inputs{k});input_key=input;if ispc,input_key=lower(input_key);end
    same=strcmp(key,input_key);
    if isfile(destination) && isfile(input)
        same=same || java.nio.file.Files.isSameFile(java.io.File(destination).toPath(),java.io.File(input).toPath());
    end
    assert(~same,'ASTRO:InputCollision','Output cannot replace an active input.');
end
assert(isfolder(fileparts(destination)) && ~isfolder(destination),...
    'ASTRO:OutputPath','Output needs an existing parent directory and a file name.');
assert(~isfile(destination),'ASTRO:OutputExists','Output already exists: %s',destination);
end
