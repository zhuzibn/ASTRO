function astro_save_payload(payload,destination,inputs)
% Serialize privately, then publish exclusively; a late writer cannot be lost.
destination=astro_output_path(destination,inputs);
assert(~isempty(destination),'ASTRO:OutputPath','Saving requires a destination.');
temporary=[tempname(fileparts(destination)) '.mat'];
assert(java.io.File(temporary).createNewFile(),'ASTRO:OutputPath','Cannot reserve temporary file.');
cleanup=onCleanup(@() remove_temporary(temporary));
save(temporary,'-struct','payload','-v7.3');
astro_output_path(destination,inputs);
try
    java.nio.file.Files.createLink(java.io.File(destination).toPath(),java.io.File(temporary).toPath());
catch exception
    if isfile(destination),error('ASTRO:OutputExists','Output appeared while saving: %s',destination);end
    rethrow(exception);
end
end

function remove_temporary(filename)
if isfile(filename),delete(filename);end % Only this invocation's reserved temporary.
end
