function check_prechange_captures(capture_file,defaults_file)
% Compare software behavior with immutable captures, including optional RNG use.
root=fileparts(fileparts(mfilename('fullpath')));addpath(root);
old=load(capture_file,'cases');defaults=load(defaults_file,'config');
[~,resolved]=astro_validate_config(astro_default_config());
names=fieldnames(defaults.config);
for k=1:numel(names),assert(isequal(resolved.(names{k}),defaults.config.(names{k})),...
        'ASTRO:Replay','Resolved default changed: %s',names{k});end
errors=zeros(1,numel(old.cases));
for k=1:numel(old.cases)
    record=old.cases{k};cfg=astro_default_config();names=fieldnames(cfg);
    for j=1:numel(names)
        if isfield(record.cfg,names{j}),cfg.(names{j})=record.cfg.(names{j});end
    end
    cfg.rng_seed=104729;cfg.atom_distribution=zeros(cfg.natomW,cfg.natomL);
    cfg.atom_distribution(1:round(numel(cfg.atom_distribution)*cfg.compositionn))=1;
    if ~isempty(record.error)
        assert(k==6 && cfg.dipolemode==1,'ASTRO:Replay','Unexpected missing old capture.');
        fprintf('UNCHANGED LIMITATION: dipole mode 1 had no executable pre-change capture\n');continue;
    end
    actual=astro_run(cfg,'');reference=record.result;
    for name={'mx','my','mz'}
        errors(k)=max(errors(k),max(abs(actual.trajectory.(name{1})-reference.(name{1})),[],'all'));
    end
    assert(errors(k)<=1e-6,'ASTRO:Replay','Pre-change trajectory mismatch in case %d.',k);
    assert(isequal(actual.trajectory.t,reference.t) && ...
        isequal(actual.atom_distribution.atomtype_,reference.atomtype));
    assert(isequal(cat(3,actual.initial_state.mx,actual.initial_state.my,actual.initial_state.mz),reference.initial));
    for name={'rng_before','rng_after'}
        assert(isequal(actual.provenance.(name{1}),reference.(name{1})));
    end
    assert(isequal(actual.provenance.gpu_rng_before,reference.gpu_before) && ...
        isequal(actual.provenance.gpu_rng_after,reference.gpu_after),'ASTRO:Replay','GPU RNG sequence changed.');
    dense_cfg=cfg;dense_cfg.savetstep=1;dense=astro_run(dense_cfg,'');
    indices=1:cfg.savetstep:numel(dense.trajectory.t);
    for name={'mx','my','mz'}
        assert(isequal(actual.trajectory.(name{1}),dense.trajectory.(name{1})(:,:,indices)),...
            'ASTRO:Replay','Output cadence changed dynamics in case %d.',k);
    end
    assert(isequal(actual.provenance.gpu_rng_after,dense.provenance.gpu_rng_after));
end
cfg=astro_default_config();cfg.natomW=4;cfg.natomL=8;cfg.rng_seed=104729;
cfg.gpusave=2*cfg.tstep;cfg.gpurun_number=3;cfg.savetstep=2;
tiny=astro_run(cfg,'');cfg.savetstep=1;dense=astro_run(cfg,'');
cfg.savetstep=2;cfg.gpusave=6*cfg.tstep;cfg.gpurun_number=1;single=astro_run(cfg,'');
for name={'mx','my','mz'}
    assert(isequal(tiny.trajectory.(name{1}),dense.trajectory.(name{1})(:,:,1:2:end)) && ...
        isequal(tiny.trajectory.(name{1}),single.trajectory.(name{1})));
end
assert(isequal(tiny.trajectory.t,(0:2:6)*cfg.tstep) && ...
    isequal(tiny.provenance.gpu_rng_after,dense.provenance.gpu_rng_after));
fprintf('PASS all resolved defaults, seven pre-change controls and minimum-chunk sampling; max %.3g\n',max(errors));
end
