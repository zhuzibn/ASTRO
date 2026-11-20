function resolved=astro_resolve_path(requested)
% Resolve MATLAB-relative paths and real ancestors, including Windows junctions.
if ~java.io.File(char(requested)).isAbsolute(),requested=fullfile(pwd,char(requested));end
ancestor=char(java.io.File(char(requested)).getAbsolutePath());suffix='';
while ~isfolder(ancestor) && ~isfile(ancestor)
    [parent,name,extension]=fileparts(ancestor);
    assert(~isempty(parent) && ~strcmp(parent,ancestor),'ASTRO:OutputPath','Cannot resolve path.');
    suffix=fullfile([name extension],suffix);ancestor=parent;
end
realpath=java.io.File(ancestor).toPath().toRealPath(javaArray('java.nio.file.LinkOption',0));
resolved=char(java.io.File(fullfile(char(realpath.toString()),suffix)).getCanonicalPath());
end
