function p=astro_source_provenance(root,dev,inputs)
% Probe the executing tree, never an unrelated caller or ancestor checkout.
p=struct('entry_point','astro_run','created_at',char(datetime('now','TimeZone','UTC',...
    'Format','yyyy-MM-dd''T''HH:mm:ss.SSSXXX')),'source_root',astro_resolve_path(root),...
    'matlab_version',version,'toolboxes',ver,'operating_system',system_dependent('getos'));
p.gpu_info=struct('available',true,'name',dev.Name,'index',dev.Index,...
    'compute_capability',dev.ComputeCapability,'driver_version',dev.GraphicsDriverVersion,...
    'toolkit_version',dev.ToolkitVersion,'total_memory_bytes',dev.TotalMemory);
p.git.root=probe(root,'rev-parse --show-toplevel');
p.git.source_checkout=p.git.root.available && strcmpi(astro_resolve_path(p.git.root.text),p.source_root);
p.git.reason='';
if ~p.git.source_checkout,p.git.reason='Git is unavailable or its top-level directory is not this source tree.';end
for row={{'head','rev-parse HEAD'},{'branch','branch --show-current'},{'status','status --short --branch'}}
    pair=row{1};
    if p.git.source_checkout,p.git.(pair{1})=probe(root,pair{2});
    else,p.git.(pair{1})=struct('exit_status',[],'text','','available',false);end
end
p.source=struct('name',{},'path',{},'sha256',{});files=dir(fullfile(root,'*.m'));
for k=1:numel(files)
    file=astro_resolve_path(fullfile(root,files(k).name));
    p.source(k)=struct('name',files(k).name,'path',file,'sha256',astro_sha256(file));
end
p.inputs=struct('path',{},'sha256',{});
for k=1:numel(inputs),p.inputs(k)=struct('path',inputs{k},'sha256',astro_sha256(inputs{k}));end
end

function value=probe(root,args)
[status,output]=system(sprintf('git -C "%s" %s',root,args));
value=struct('exit_status',status,'text',strtrim(output),'available',status==0);
end
