function astro_result=astro_run(config,output_file)
%ASTRO_RUN Validated function-local GPU simulation; '' returns only in memory.
root=fileparts(mfilename('fullpath'));original=pwd;oldpath=path;oldrng=rng;
cleanup=onCleanup(@() restore(original,oldpath,oldrng));
cd(root);addpath(root,'-begin');
[config,effective]=astro_validate_config(config);
if nargin<2,output_file=fullfile(original,'final.mat');end
if (ischar(output_file) || (isstring(output_file) && isscalar(output_file) && ~ismissing(output_file))) && ...
        ~isempty(char(output_file)) && ~java.io.File(char(output_file)).isAbsolute()
    output_file=fullfile(original,char(output_file));
end
inputs={};sites=config.atom_distribution;spins=config.initial_state;
if config.load_fixed_atom_distrib || config.save_fixed_atom_distrib
    effective.distribution_file=caller_file(config.distribution_file,original);
end
if config.load_fixed_atom_distrib
    assert(isfile(effective.distribution_file),'ASTRO:InvalidInputFile','Missing distribution input.');
    loaded=load(effective.distribution_file,'atomtype_');
    assert(isfield(loaded,'atomtype_') && isa(loaded.atomtype_,'double') && ...
        ~issparse(loaded.atomtype_) && isreal(loaded.atomtype_),...
        'ASTRO:InvalidInputFile','Distribution input needs real double atomtype_.');
    sites=astro_validate_atom_distribution(loaded.atomtype_,config.natomW,config.natomL,config.compositionn);
    inputs{end+1}=effective.distribution_file;
end
if config.loadstartm
    effective.startmname=caller_file(config.startmname,original);
    assert(isfile(effective.startmname),'ASTRO:InvalidInputFile','Missing restart input.');
    loaded=load(effective.startmname,'mmxstart','mmystart','mmzstart','natomWcheck','natomLcheck');
    required={'mmxstart','mmystart','mmzstart','natomWcheck','natomLcheck'};
    assert(all(isfield(loaded,required)) && isequal(loaded.natomWcheck,config.natomW) && ...
        isequal(loaded.natomLcheck,config.natomL),'ASTRO:InvalidInputFile','Restart dimensions/variables are invalid.');
    spins=cat(3,loaded.mmxstart,loaded.mmystart,loaded.mmzstart);
    astro_validate_initial_state(spins,config.natomW,config.natomL);inputs{end+1}=effective.startmname;
end
output_file=astro_output_path(output_file,inputs);
if config.save_fixed_atom_distrib
    destination=astro_output_path(effective.distribution_file,inputs);
    if ~isempty(config.rng_seed),rng(config.rng_seed,'twister');end
    atomtype_=zeros(config.natomW,config.natomL);
    atomtype_(randperm(effective.natom,round(effective.natom*config.compositionn)))=1;
    astro_save_payload(struct('atomtype_',atomtype_),destination,inputs);
    error('ASTRO:DistributionSaved','Distribution saved; run again with load_fixed_atom_distrib=1 and save_fixed_atom_distrib=0.');
end
dev=gpuDevice;oldgpu=gpurng;gpu_cleanup=onCleanup(@() gpurng(oldgpu));
if ~isempty(config.rng_seed)
    rng(config.rng_seed,'twister');gpurng(config.rng_seed);
elseif ~config.load_fixed_atom_distrib
    rng('shuffle');
end
provenance=astro_source_provenance(root,dev,inputs);
provenance.rng_before=rng;provenance.gpu_rng_before=gpurng;
wait(dev);timer=tic;
[atomtype_,mx_init,my_init,mz_init,mmx,mmy,mmz,t,integration_seconds]=simulate(effective,sites,spins,dev);
wait(dev);elapsed=toc(timer);
provenance.rng_after=rng;provenance.gpu_rng_after=gpurng;
provenance.rng_policy='Explicit seed sets CPU twister and current GPU; otherwise legacy CPU shuffle/file policy. Caller states restored.';
provenance.elapsed_seconds=elapsed;provenance.output_file=output_file;
provenance.integration_seconds=integration_seconds;
for k=1:numel(provenance.source)
    assert(strcmp(astro_sha256(provenance.source(k).path),provenance.source(k).sha256),...
        'ASTRO:SourceChanged','Source changed during integration.');
end
astro_result=astro_build_production_result(effective,atomtype_,mx_init,my_init,mz_init,...
    mmx,mmy,mmz,t,elapsed,output_file,config,provenance);
if ~isempty(output_file),astro_save_payload(struct('astro_result',astro_result),output_file,inputs);end
end

function [atomtype_,mx_init,my_init,mz_init,mmx,mmy,mmz,t,integration_seconds]=simulate(effective,sites,spins,dev)
constantfile;names=fieldnames(effective);
for k=1:numel(names),eval([names{k} '=effective.(names{k});']);end
% File I/O was validated above. Retain the historical random draw before an
% explicit site matrix replaces generated sites (including benchmark replay).
load_fixed_atom_distrib=0;save_fixed_atom_distrib=0;loadstartm=0;
systemgeneration;
if ~isempty(sites)
    atomtype_=sites;
    [mx_init,my_init,mz_init]=astro_initial_spin_state(atomtype_,natomW,natomL,dwcalc);
end
if ~isempty(spins),mx_init=spins(:,:,1);my_init=spins(:,:,2);mz_init=spins(:,:,3);end
t=(0:savetstep:totstep)*tstep;
wait(dev);integration_timer=tic;
integrate_llg;
wait(dev);integration_seconds=toc(integration_timer);
end

function value=caller_file(value,folder)
if ~java.io.File(value).isAbsolute(),value=fullfile(folder,value);end
value=astro_resolve_path(value);
end

function restore(folder,oldpath,oldrng)
cd(folder);path(oldpath);rng(oldrng);
end
