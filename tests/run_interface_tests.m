% Validated inputs, file ownership, caller isolation and schema-2 round trip.
interface_checks(fileparts(fileparts(mfilename('fullpath'))));

function interface_checks(root)
original=pwd;oldpath=path;oldrng=rng;cleanup=onCleanup(@() restore(original,oldpath,oldrng));
cd(root);addpath(root,'-begin');
out=fullfile(root,'benchmark','candidates',['interface-' char(java.util.UUID.randomUUID())]);mkdir(out);
cfg=astro_default_config();failures=0;
reject(rmfield(cfg,'alp'));bad=cfg;bad.extra=1;reject(bad);bad=cfg;bad.msRE=1;reject(bad);
names=fieldnames(cfg);
for k=1:numel(names)
    if isnumeric(cfg.(names{k})) && isscalar(cfg.(names{k}))
        bad=cfg;bad.(names{k})=NaN;reject(bad);
    end
end
for row={{'alp',-1},{'alp',single(.1)},{'alp',sparse(.1)},{'alp',realmax},...
        {'Ksim',realmax},{'musRE',realmin*eps},{'tz',realmin*eps},{'d',realmin},...
        {'natomW',1},{'natomL',2.5},{'gpurun_number',0},{'savetstep',3},...
        {'rk4',0},{'rk4',2},{'bc',2},{'dipolemode',4},{'DMIenable',2},...
        {'gpusave',1.1*cfg.tstep},{'psjSHE',[0 0 0]},{'Hext',[0;0;0]},...
        {'rng_seed',-1},{'rng_seed',2^32},{'rng_seed',{}},{'atom_distribution',{}},...
        {'initial_state',zeros(2,2,3)},{'startmname',''},{'distribution_file',NaN},...
        {'Hext',[realmax 0 0]},{'thetaSH',realmax}}
    pair=row{1};bad=cfg;bad.(pair{1})=pair{2};reject(bad);
end
bad=cfg;bad.load_fixed_atom_distrib=1;bad.save_fixed_atom_distrib=1;reject(bad);
bad=cfg;bad.dipolemode=3;bad.natom_mc_W=3;reject(bad);
bad=cfg;bad.enablefixedge=1;bad.fixededgeL=15;reject(bad);
bad=cfg;bad.enablefixedge=1;bad.mzleft=2;reject(bad);
bad=cfg;bad.load_fixed_atom_distrib=1;bad.distribution_file=fullfile(out,'missing.mat');reject_run(bad,'ASTRO:InvalidInputFile');
bad=cfg;bad.loadstartm=1;bad.startmname=fullfile(out,'missing.mat');reject_run(bad,'ASTRO:InvalidInputFile');
% Every changed derived dependency is checked against an independent expression.
[ele,mub,hbar]=test_constants(root);
changed=cfg;changed.d=2*cfg.d;changed.tz=3*cfg.tz;changed.gRE=2.1;
changed.musTM=1.2*cfg.musTM;changed.DMIenable=0;changed.jcSOT=-3e9;
changed.psjSHE=[1 0 0];changed.SOT_FLT=1;changed.chi=.3;
[~,e]=astro_validate_config(changed);
assert(e.gamRE==changed.gRE*mub/(hbar*ele) && e.msTM==changed.musTM/changed.d^3 && e.Dsim==0);
assert(e.BDSOTTM==hbar/2*changed.thetaSH*changed.jcSOT/(e.msTM*changed.tz));
assert(e.BFSOTTM==changed.chi*e.BDSOTTM && e.psjSHEx==1 && e.psjSHEy==0);
assert(e.tz==changed.tz && changed.tz==3*cfg.tz); % thickness is an independent input
check_paths(root,out);

cfg.natomW=4;cfg.natomL=8;cfg.gpusave=8*cfg.tstep;cfg.gpurun_number=3;cfg.savetstep=2;cfg.rng_seed=7;
cfg.atom_distribution=zeros(4,8);cfg.atom_distribution(1:3)=1;
before_rng=rng;before_gpu=gpurng;before_pwd=pwd;before_path=path;
result=astro_run(cfg,'');assert(strcmp(result.schema_version,'2.0'));
assert(isequal(rng,before_rng) && isequal(gpurng,before_gpu) && strcmp(pwd,before_pwd) && strcmp(path,before_path));
assert(isequal(result.requested_configuration,cfg) && isequal(result.trajectory.t,(0:2:24)*cfg.tstep));
file=fullfile(out,'result.mat');saved=astro_run(cfg,file);loaded=load(file);
assert(isequaln(saved,loaded.astro_result));variables=whos('-file',file);assert(numel(variables)==1 && strcmp(variables.name,'astro_result'));
reject_destination(@() astro_run(cfg,file),'ASTRO:OutputExists');
assert(isequal(result.trajectory,saved.trajectory) && isequal(result.provenance.rng_after,saved.provenance.rng_after));
assert(saved.provenance.git.source_checkout && saved.provenance.git.status.available);
for k=1:numel(saved.provenance.source)
    record=saved.provenance.source(k);assert(strcmp(record.sha256,astro_sha256(record.path)));
end
% Named loads cannot inject unrelated solver/configuration variables.
atomtype_=cfg.atom_distribution;rk4=0;distribution=fullfile(out,'sites.mat');save(distribution,'atomtype_','rk4');
filecfg=cfg;filecfg.atom_distribution=[];filecfg.load_fixed_atom_distrib=1;filecfg.distribution_file=distribution;
fromfile=astro_run(filecfg,'');assert(isequal(fromfile.trajectory,result.trajectory) && fromfile.effective_configuration.rk4==1);
assert(numel(fromfile.provenance.inputs)==1 && strcmp(fromfile.provenance.inputs.sha256,astro_sha256(distribution)));
atomtype_=sparse(cfg.atom_distribution);sparse_input=fullfile(out,'sparse-sites.mat');save(sparse_input,'atomtype_');
filecfg.distribution_file=sparse_input;reject_run(filecfg,'ASTRO:InvalidInputFile');
mmxstart=result.initial_state.mx;mmystart=result.initial_state.my;mmzstart=result.initial_state.mz;
natomWcheck=4;natomLcheck=8;restart=fullfile(out,'restart.mat');save(restart,'mmxstart','mmystart','mmzstart','natomWcheck','natomLcheck','rk4');
filecfg=cfg;filecfg.loadstartm=1;filecfg.startmname=restart;
restarted=astro_run(filecfg,'');assert(isequal(restarted.trajectory,result.trajectory));
mmxstart(1)=NaN;invalid_restart=fullfile(out,'invalid-restart.mat');
save(invalid_restart,'mmxstart','mmystart','mmzstart','natomWcheck','natomLcheck');
filecfg.startmname=invalid_restart;reject_run(filecfg,'ASTRO:InvalidInitialState');
mmxstart=result.initial_state.mx;natomWcheck=5;invalid_dimensions=fullfile(out,'invalid-dimensions.mat');
save(invalid_dimensions,'mmxstart','mmystart','mmzstart','natomWcheck','natomLcheck');
filecfg.startmname=invalid_dimensions;reject_run(filecfg,'ASTRO:InvalidInputFile');
filecfg.startmname=distribution;reject_run(filecfg,'ASTRO:InvalidInputFile');
filecfg=cfg;filecfg.initial_state=cat(3,mmxstart,mmystart,mmzstart);filecfg.loadstartm=1;reject(filecfg);
filecfg=cfg;filecfg.load_fixed_atom_distrib=1;reject(filecfg);
filecfg=cfg;filecfg.atom_distribution=[];filecfg.save_fixed_atom_distrib=1;filecfg.distribution_file=fullfile(out,'generated-sites.mat');
reject_run(filecfg,'ASTRO:DistributionSaved');assert(isfile(filecfg.distribution_file));
reject_run(filecfg,'ASTRO:OutputExists');
% A competing writer wins; publication must leave its bytes untouched.
late=fullfile(out,'late.mat');astro_output_path(late,{});write_text(late,'late writer');
reject_destination(@() astro_save_payload(struct('astro_result',result),late,{}),'ASTRO:OutputExists');
assert(strcmp(fileread(late),'late writer'));

% Caller shadow functions cannot supply coefficients or constants.
shadow=fullfile(out,'shadow');mkdir(shadow);
write_text(fullfile(shadow,'constantfile.m'),"error('ASTRO:Shadow','shadow constants');");
write_text(fullfile(shadow,'astro_torque_coefficients.m'),"function varargout=astro_torque_coefficients(varargin),error('ASTRO:Shadow','shadow torque');end");
runner=@astro_run;factory=@astro_default_config;cd(shadow);addpath(shadow,'-begin');
shadow_path=path;shadow_rng=rng;shadow_gpu=gpurng;
assert(isequal(factory(),astro_default_config()));
shadow_result=runner(cfg,'');assert(isequal(shadow_result.trajectory,result.trajectory));
assert(strcmp(pwd,shadow) && strcmp(path,shadow_path) && isequal(rng,shadow_rng) && isequal(gpurng,shadow_gpu));
cd(root);path(before_path);
check_snapshot_and_main(root,out);
fprintf('PASS ASTRO interface: %d invalid configs, derived inputs, files/aliases, schema, provenance, RNG, shadow/snapshot/main; %s\n',failures,out);

    function reject(value)
        try,astro_validate_config(value);error('ASTRO:TestFailure','Invalid input accepted.');
        catch exception,assert(startsWith(exception.identifier,'ASTRO:') && ~strcmp(exception.identifier,'ASTRO:TestFailure'),exception.message);end
        failures=failures+1;
    end
end

function reject_run(cfg,identifier)
reject_destination(@() astro_run(cfg,''),identifier);
end

function [ele,mub,hbar]=test_constants(root)
run(fullfile(root,'constantfile.m'));
end

function reject_destination(callback,identifier)
try,callback();error('ASTRO:TestFailure','Expected rejection was missing.');
catch exception,assert(strcmp(exception.identifier,identifier),'ASTRO:TestFailure','Wrong rejection: %s',exception.message);end
end

function check_paths(root,out)
source=fullfile(out,'guard-copy');mkdir(fullfile(source,'benchmark','baseline'));
for name={'astro_output_path.m','astro_resolve_path.m'},copyfile(fullfile(root,name{1}),source);end
oldcwd=pwd;oldpath=path;cleanup=onCleanup(@() restore(oldcwd,oldpath,rng));
cd(source);addpath(source,'-begin');clear astro_output_path astro_resolve_path;rehash;
baseline=fullfile(source,'benchmark','baseline');manifest=fullfile(baseline,'preservation_manifest.json');write_text(manifest,'protected');
input=fullfile(out,'active-input.mat');write_text(input,'input');
alias=fullfile(out,'input-hardlink.mat');java.nio.file.Files.createLink(java.io.File(alias).toPath(),java.io.File(input).toPath());
paths={fullfile(baseline,'new.mat'),fullfile('benchmark','baseline','new.mat'),manifest};
if ispc
    junction=fullfile(out,'baseline-junction');[status,message]=system(sprintf('cmd /c mklink /J "%s" "%s"',junction,baseline));assert(status==0,message);
    paths=[paths,{fullfile(junction,'new.mat'),upper(manifest)}];
end
for k=1:numel(paths),reject_destination(@() astro_output_path(paths{k},{}),'ASTRO:ProtectedBaseline');end
reject_destination(@() astro_output_path(input,{input}),'ASTRO:InputCollision');
reject_destination(@() astro_output_path(alias,{input}),'ASTRO:InputCollision');
ordinary=fullfile(out,'ordinary.mat');write_text(ordinary,'keep');
reject_destination(@() astro_output_path(ordinary,{}),'ASTRO:OutputExists');
assert(strcmp(fileread(manifest),'protected') && strcmp(fileread(input),'input') && strcmp(fileread(alias),'input'));
assert(~isempty(astro_output_path(fullfile(out,'fresh.mat'),{})));
cd(oldcwd);path(oldpath);clear astro_output_path astro_resolve_path;rehash;
end

function check_snapshot_and_main(root,out)
copy=fullfile(out,'snapshot');mkdir(copy);files=dir(fullfile(root,'*.m'));
for k=1:numel(files),copyfile(fullfile(root,files(k).name),copy);end
factory=fullfile(copy,'astro_default_config.m');source=fileread(factory);
source=strrep(source,'config.natomW = 20;','config.natomW = 4;');source=strrep(source,'config.natomL = 30;','config.natomL = 8;');
source=strrep(source,'config.gpusave = 1e-12;','config.gpusave = 1.6e-15;');source=strrep(source,'config.savetstep = 100;','config.savetstep = 2;');
source=strrep(source,'config.rng_seed = [];','config.rng_seed = 7;');write_text(factory,source);
oldcwd=pwd;oldpath=path;cleanup=onCleanup(@() restore(oldcwd,oldpath,rng));
cd(copy);addpath(copy,'-begin');clear astro_run astro_default_config astro_validate_config;rehash;
cfg=astro_default_config();expected=astro_run(cfg,'');
assert(~expected.provenance.git.source_checkout && ~expected.provenance.git.head.available && ~isempty(expected.provenance.git.reason));
actual=run_main(copy,fullfile(out,'main-result.mat'));assert(isequal(actual.trajectory,expected.trajectory));
assert(isequal(actual.requested_configuration,cfg));
cd(oldcwd);path(oldpath);clear astro_run astro_default_config astro_validate_config;rehash;
end

function result=run_main(root,output)
astro_output_file=output;run(fullfile(root,'main.m'));result=astro_result;
end

function write_text(file,value)
f=fopen(file,'w');assert(f>=0);cleanup=onCleanup(@() fclose(f));fprintf(f,'%s',value);
end

function restore(folder,oldpath,oldrng)
cd(folder);path(oldpath);rng(oldrng);
end
