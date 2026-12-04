% CPU-only full-input/manifest checks. All reference sets here are synthetic
% disposable fixtures; no fixture is accepted regression evidence.
test_repo = fileparts(fileparts(mfilename('fullpath')));
addpath(test_repo, fullfile(test_repo, 'benchmark'));
test_root = tempname; mkdir(test_root);
legacy_file = fullfile(test_repo, 'benchmark', 'baseline', 'current', 'output', 'baseline_result.mat');
legacy = load(legacy_file);
manifest = struct('schema_version', '1.0', 'status', 'accepted', ...
    'acceptance_record', 'DISPOSABLE TEST FIXTURE ONLY; never accepted for science');
for mode = {'current', 'quick'}
    name = mode{1}; folder = fullfile(test_root, name); mkdir(folder);
    fixed_file = fullfile(test_repo, 'benchmark', 'baseline', name, 'input', 'baseline_atomtype.mat');
    fixed = load(fixed_file);
    cfg = astro_default_config(); cfg.natomW = fixed.natomW; cfg.natomL = fixed.natomL;
    cfg.atom_distribution = fixed.atomtype_; cfg.rng_seed = 104729;
    [cfg, effective] = astro_validate_config(cfg);
    candidate = legacy; candidate.benchmark_mode = name;
    candidate.natomW = cfg.natomW; candidate.natomL = cfg.natomL;
    candidate.seed_used = fixed.seed_used; candidate.atomtype_ = fixed.atomtype_;
    [candidate.mx_init, candidate.my_init, candidate.mz_init] = astro_initial_spin_state( ...
        fixed.atomtype_, cfg.natomW, cfg.natomL, cfg.dwcalc);
    if strcmp(name, 'quick')
        for component = {'x', 'y', 'z'}
            axis = component{1}; initial = candidate.(['m' axis '_init']);
            candidate.(['mm' axis]) = repmat(initial, 1, 1, numel(candidate.t));
            candidate.(['final_m' axis]) = initial;
            candidate.(['avg_m' axis '_final']) = mean(initial(:));
        end
        norms = sqrt(candidate.mx_init.^2 + candidate.my_init.^2 + candidate.mz_init.^2);
        candidate.spin_norm_min = min(norms(:)); candidate.spin_norm_max = max(norms(:));
        candidate.spin_norm_mean = mean(norms(:)); candidate.spin_norm_max_abs_error = max(abs(norms(:)-1));
    end
    production = astro_build_production_result(effective, fixed.atomtype_, ...
        candidate.mx_init, candidate.my_init, candidate.mz_init, ...
        candidate.mmx, candidate.mmy, candidate.mmz, candidate.t, 0, '', cfg, struct());
    p = struct('requested_configuration', cfg, 'effective_configuration', effective, ...
        'units', production.units, 'solver', production.solver, ...
        'benchmark_input', struct('path', fixed_file, 'sha256', astro_sha256(fixed_file)), ...
        'rng_policy', 'synthetic fixture', ...
        'rng_before', struct('Type', 'fixture', 'Seed', 104729, 'State', uint32(1)), ...
        'gpu_rng_before', struct('Type', 'fixture', 'Seed', 104729, 'State', uint32(1)));
    candidate.production_provenance = p;
    inputs = benchmark_result_inputs(candidate);
    kind = 'candidate'; if strcmp(name, 'current'), kind = 'supplemental_replay'; end
    reference_contract = struct('schema_version', '1.0', 'mode', name, ...
        'kind', kind, 'inputs', inputs, 'provenance', p, 'evidence', 'synthetic fixture');
    save(fullfile(folder, 'contract.mat'), 'reference_contract');
    save(fullfile(folder, 'candidate.mat'), '-struct', 'candidate');
    if strcmp(name, 'current')
        copyfile(legacy_file, fullfile(folder, 'reference.mat'));
    else
        save(fullfile(folder, 'reference.mat'), '-struct', 'candidate');
    end
    copyfile(fixed_file, fullfile(folder, 'input.mat'));
    fid = fopen(fullfile(folder, 'metadata.md'), 'w'); fprintf(fid, 'Synthetic fixture only.'); fclose(fid);
    entry = struct('mode', name, 'input', artifact(test_root, name, 'input.mat'), ...
        'result', artifact(test_root, name, 'reference.mat'), ...
        'contract', artifact(test_root, name, 'contract.mat'), ...
        'metadata', artifact(test_root, name, 'metadata.md'));
    if strcmp(name, 'current'), manifest.modes = entry; else, manifest.modes(2) = entry; end
end
manifest_file = fullfile(test_root, 'acceptance_manifest.json');
write_manifest(manifest_file, manifest);
current_file = fullfile(test_root, 'current', 'candidate.mat');
quick_file = fullfile(test_root, 'quick', 'candidate.mat');
assert(compare_to_baseline(current_file, test_root));
assert(compare_to_baseline(quick_file, test_root));
assert(compare_to_baseline(current_file, current_file));
expect_error(@() compare_to_baseline(legacy_file, test_root), 'ASTRO:MissingBenchmarkContract');

% These formerly omitted fields can differ while all legacy fields and raw
% spins stay identical. Derive a consistent effective config in each case.
for field = {'tz', 'chi', 'chiSTT', 'natom_mc_W', 'fixededgeL', 'mxleft', 'rng_seed'}
    changed = load(current_file); cfg = changed.production_provenance.requested_configuration;
    cfg.(field{1}) = cfg.(field{1}) + 1;
    [cfg, effective] = astro_validate_config(cfg);
    changed.production_provenance.requested_configuration = cfg;
    changed.production_provenance.effective_configuration = effective;
    changed_file = fullfile(test_root, 'changed.mat'); save(changed_file, '-struct', 'changed');
    assert(~compare_to_baseline(changed_file, test_root), 'Omitted input passed: %s', field{1});
    assert(~compare_to_baseline(changed_file, current_file));
end
for field = {'units', 'solver', 'rng_before', 'gpu_rng_before', 'benchmark_input'}
    changed = load(current_file);
    switch field{1}
        case 'units', changed.production_provenance.units.time = 'ps';
        case 'solver', changed.production_provenance.solver.sampling = 'wrong';
        case 'rng_before', changed.production_provenance.rng_before.State = uint32(2);
        case 'gpu_rng_before', changed.production_provenance.gpu_rng_before.State = uint32(2);
        case 'benchmark_input', changed.production_provenance.benchmark_input.sha256 = repmat('0', 1, 64);
    end
    save(changed_file, '-struct', 'changed');
    assert(~compare_to_baseline(changed_file, test_root));
end
changed = load(current_file);
changed.production_provenance.effective_configuration.tz = 1;
save(changed_file, '-struct', 'changed');
expect_error(@() compare_to_baseline(changed_file, test_root), 'ASTRO:InvalidBenchmarkContract');
changed = load(current_file);
changed.production_provenance.requested_configuration = rmfield( ...
    changed.production_provenance.requested_configuration, 'tz');
save(changed_file, '-struct', 'changed');
expect_error(@() compare_to_baseline(changed_file, test_root), 'ASTRO:InvalidBenchmarkContract');

for field = {'units', 'solver'}
    changed = load(current_file);
    names = fieldnames(changed.production_provenance.(field{1}));
    changed.production_provenance.(field{1}) = rmfield(changed.production_provenance.(field{1}), names{1});
    save(changed_file, '-struct', 'changed');
    expect_error(@() compare_to_baseline(changed_file, changed_file), 'ASTRO:InvalidBenchmarkContract');
end

% Missing/corrupt inventory rejects even when the selected mode is intact.
for role = {'input', 'result', 'contract', 'metadata'}
    bad = manifest; bad.modes(2).(role{1}).sha256 = repmat('0', 1, 64);
    write_manifest(manifest_file, bad);
    expect_error(@() compare_to_baseline(current_file, test_root), 'ASTRO:ReferenceHashMismatch');
    bad.modes(2).(role{1}).path = 'absent.mat'; write_manifest(manifest_file, bad);
    expect_error(@() compare_to_baseline(current_file, test_root), 'ASTRO:MissingBaseline');
end
bad = manifest; bad.modes(2) = []; write_manifest(manifest_file, bad);
expect_error(@() compare_to_baseline(current_file, test_root), 'ASTRO:InvalidReferenceManifest');
bad = manifest; bad.status = 'proposed'; write_manifest(manifest_file, bad);
expect_error(@() compare_to_baseline(current_file, test_root), 'ASTRO:InvalidReferenceManifest');
bad = manifest; bad.modes(1).input.path = '../escape.mat'; write_manifest(manifest_file, bad);
expect_error(@() compare_to_baseline(current_file, test_root), 'ASTRO:InvalidReferenceManifest');
write_manifest(manifest_file, manifest);
assert(compare_to_baseline(current_file, test_root));
fprintf('ASTRO full-input/reference contract checks passed. Fixtures: %s\n', test_root);

function item = artifact(root, mode, name)
item = struct('path', [mode '/' name], 'sha256', astro_sha256(fullfile(root, mode, name)));
end
function write_manifest(file, value)
fid = fopen(file, 'w'); assert(fid >= 0); cleanup = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', jsonencode(value, PrettyPrint=true));
end
function expect_error(action, identifier)
try
    action();
catch failure
    assert(strcmp(failure.identifier, identifier), 'Expected %s, got %s: %s', ...
        identifier, failure.identifier, failure.message);
    fprintf('Rejected as expected: %s\n', identifier); return
end
error('Expected rejection did not occur: %s', identifier);
end
