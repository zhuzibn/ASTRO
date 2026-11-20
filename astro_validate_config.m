function [config,effective]=astro_validate_config(config)
%ASTRO_VALIDATE_CONFIG Validate nominal inputs and derive consumed values once.
root=fileparts(mfilename('fullpath'));oldcwd=pwd;oldpath=path;
cleanup=onCleanup(@() restore(oldcwd,oldpath));cd(root);addpath(root,'-begin');
defaults=astro_default_config();
assert(isstruct(config) && isscalar(config),'ASTRO:InvalidConfig','config must be a scalar struct.');
assert(isequal(sort(fieldnames(config)),sort(fieldnames(defaults))),...
    'ASTRO:InvalidConfig','Supply exactly the editable fields returned by astro_default_config; derived fields are not inputs.');
special={'startmname','distribution_file','atom_distribution','initial_state','rng_seed','Hext','psjSHE','psjSTT'};
names=setdiff(fieldnames(config),special);
for k=1:numel(names)
    x=config.(names{k});
    assert((isa(x,'double') || islogical(x)) && ~issparse(x) && isscalar(x) && isreal(x) && isfinite(x),...
        'ASTRO:InvalidConfig','%s must be a finite real scalar.',names{k});
end
flags={'bc','DMIenable','dwcalc','thermalenable','loadstartm','load_fixed_atom_distrib',...
    'save_fixed_atom_distrib','enablefixedge','SOT_DLT','SOT_FLT','STT_DLT','STT_FLT'};
for k=1:numel(flags)
    assert(ismember(config.(flags{k}),[0 1]),'ASTRO:InvalidConfig','%s must be 0 or 1.',flags{k});
end
for name=setdiff(names,flags)'
    assert(isa(config.(name{1}),'double'),'ASTRO:InvalidConfig','%s must be double.',name{1});
end
assert(config.rk4==1,'ASTRO:UnsupportedSolver','Only rk4=1 is supported.');
assert(ismember(config.dipolemode,0:3),'ASTRO:InvalidConfig','dipolemode must be 0, 1, 2 or 3.');
positive={'gTM','gRE','musRE','musTM','d','tz','tstep','gpusave'};
for k=1:numel(positive),assert(config.(positive{k})>0,'ASTRO:InvalidConfig','%s must be positive.',positive{k});end
for name={'alp','Ksim','T'},assert(config.(name{1})>=0,'ASTRO:InvalidConfig','%s must be nonnegative.',name{1});end
integers={'natomW','natomL','natom_mc_W','natom_mc_L','fixededgeL','gpurun_number','savetstep'};
for k=1:numel(integers)
    x=config.(integers{k});assert(x>=1 && x==fix(x) && x<=flintmax,...
        'ASTRO:InvalidConfig','%s must be a positive exact integer.',integers{k});
end
assert(config.natomW>=2 && config.natomL>=2,'ASTRO:InvalidConfig','Both lattice dimensions must be at least two.');
assert(config.compositionn>=0 && config.compositionn<=1,'ASTRO:InvalidConfig','compositionn must lie in [0,1].');
for name={'Hext','psjSHE','psjSTT'}
    x=config.(name{1});assert(isa(x,'double') && ~issparse(x) && isreal(x) && isequal(size(x),[1 3]) && all(isfinite(x)),...
        'ASTRO:InvalidConfig','%s must be a finite real 1-by-3 double vector.',name{1});
end
for name={'psjSHE','psjSTT'}
    assert(abs(norm(config.(name{1}))-1)<=1e-12,'ASTRO:InvalidConfig','%s must be a unit vector.',name{1});
end
for name={'startmname','distribution_file'}
    x=config.(name{1});assert((ischar(x) && isrow(x) && ~isempty(strtrim(x))) || ...
        (isstring(x) && isscalar(x) && ~ismissing(x) && strlength(strtrim(x))>0),...
        'ASTRO:InvalidConfig','%s must be a nonempty file path.',name{1});
    config.(name{1})=char(x);
end
x=config.rng_seed;
assert(isa(x,'double') && ~issparse(x) && isreal(x) && (isequal(size(x),[0 0]) || ...
    (isscalar(x) && isfinite(x) && x==fix(x) && x>=0 && x<=2^32-1)),...
    'ASTRO:InvalidConfig','rng_seed must be [] or an integer in [0,2^32-1].');
for name={'atom_distribution','initial_state'}
    assert(isa(config.(name{1}),'double') && ~issparse(config.(name{1})) && isreal(config.(name{1})),...
        'ASTRO:InvalidConfig','%s must be real full double arrays or [].',name{1});
end
assert(~(config.load_fixed_atom_distrib && config.save_fixed_atom_distrib),...
    'ASTRO:InvalidConfig','Distribution load and save are mutually exclusive.');
assert(isempty(config.atom_distribution) || ~(config.load_fixed_atom_distrib || config.save_fixed_atom_distrib),...
    'ASTRO:InvalidConfig','An explicit site matrix conflicts with distribution file I/O.');
assert(isempty(config.initial_state) || ~config.loadstartm,...
    'ASTRO:InvalidConfig','Explicit initial spins conflict with restart loading.');
if ~isempty(config.atom_distribution)
    assert(isa(config.atom_distribution,'double') && isreal(config.atom_distribution),...
        'ASTRO:InvalidConfig','atom_distribution must be a real double matrix.');
    astro_validate_atom_distribution(config.atom_distribution,config.natomW,config.natomL,config.compositionn);
end
if ~isempty(config.initial_state),astro_validate_initial_state(config.initial_state,config.natomW,config.natomL);end
if config.dipolemode==3
    assert(mod(config.natomW,config.natom_mc_W)==0 && mod(config.natomL,config.natom_mc_L)==0,...
        'ASTRO:InvalidConfig','Macrocell dimensions must divide the lattice dimensions.');
end
if config.enablefixedge
    assert(2*config.fixededgeL<config.natomL,'ASTRO:InvalidConfig','Legacy fixed-edge ranges must not overlap.');
    assert(abs(norm([config.mxleft config.myleft config.mzleft])-1)<=1e-12 && ...
        abs(norm([config.mxright config.myright config.mzright])-1)<=1e-12,...
        'ASTRO:InvalidConfig','Both fixed-edge spins must be unit vectors.');
end
run(fullfile(root,'constantfile.m'));
effective=config;
effective.gamTM=config.gTM*mub/(hbar*ele);effective.gamRE=config.gRE*mub/(hbar*ele);
effective.msRE=config.musRE/config.d^3;effective.msTM=config.musTM/config.d^3;
effective.Dsim=config.Dsim*config.DMIenable;
effective.psjSHEx=config.psjSHE(1);effective.psjSHEy=config.psjSHE(2);effective.psjSHEz=config.psjSHE(3);
effective.psjSTTx=config.psjSTT(1);effective.psjSTTy=config.psjSTT(2);effective.psjSTTz=config.psjSTT(3);
[effective.BDSOTRE,effective.BDSOTTM,effective.BFSOTRE,effective.BFSOTTM,...
 effective.BDSTTRE,effective.BDSTTTM,effective.BFSTTRE,effective.BFSTTTM]=astro_torque_coefficients(effective,hbar);
ratio=config.gpusave/config.tstep;effective.gpusteps=round(ratio);
assert(isfinite(ratio) && ratio<=flintmax && effective.gpusteps>=2 && ...
    abs(ratio-effective.gpusteps)<=32*eps(ratio) && mod(effective.gpusteps,config.savetstep)==0,...
    'ASTRO:InvalidConfig','Each chunk must contain an integer number (at least two) of updates divisible by savetstep.');
effective.natom=config.natomW*config.natomL;effective.runtime=config.gpurun_number*config.gpusave;
effective.totstep=round(effective.runtime/config.tstep);
assert(effective.totstep==effective.gpusteps*config.gpurun_number && ...
    effective.totstep<=flintmax && effective.natom<=flintmax,...
    'ASTRO:InvalidConfig','Derived lattice/run counts are not exact finite integers.');
effective.final_m_savestep=effective.totstep/config.savetstep+1;
derived=setdiff(fieldnames(effective),fieldnames(config));derived=[derived;{'Dsim'}];
for k=1:numel(derived)
    assert(all(isfinite(effective.(derived{k})),'all'),'ASTRO:InvalidConfig','Nonfinite derived %s.',derived{k});
end
assert(effective.msRE>0 && effective.msTM>0 && effective.gamRE>0 && effective.gamTM>0,...
    'ASTRO:InvalidConfig','Derived material coefficients must be positive and finite.');
scales=[effective.gamRE effective.gamTM]/(1+config.alp^2);
fields=[config.Jgdgd config.Jfefe config.Jfegd 2*config.Ksim effective.Dsim]/min(config.musRE,config.musTM);
fields=[fields config.Hext effective.BDSOTRE effective.BDSOTTM effective.BFSOTRE effective.BFSOTTM ...
    effective.BDSTTRE effective.BDSTTTM effective.BFSTTRE effective.BFSTTTM];
assert(all(isfinite(scales)) && all(scales>0) && all(isfinite(fields)),...
    'ASTRO:InvalidConfig','Derived field/solver coefficients overflow or underflow.');
assert(all(isfinite(fields*max(scales))),'ASTRO:InvalidConfig','Derived field derivatives overflow.');
if config.thermalenable
    noise=sqrt(2*kb*config.T*config.alp./([config.musRE config.musTM].* ...
        [effective.gamRE effective.gamTM]*config.tstep));
    assert(all(isfinite(noise)),'ASTRO:InvalidConfig','Derived thermal amplitudes are nonfinite.');
end
end

function restore(folder,oldpath)
cd(folder);path(oldpath);
end
