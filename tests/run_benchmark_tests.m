% CPU-only benchmark comparison and output-protection regression checks.
% matlab -batch "run('tests/run_benchmark_tests.m')"

test_repo = fileparts(fileparts(mfilename('fullpath')));
addpath(test_repo, fullfile(test_repo, 'benchmark'));
test_root = tempname;
mkdir(test_root);
reference_file = fullfile(test_repo, 'benchmark', 'baseline', 'current', ...
    'output', 'baseline_result.mat');
reference = load(reference_file);
candidate_file = fullfile(test_root, 'candidate.mat');
mutated_reference_file = fullfile(test_root, 'mutated_reference.mat');

if ~isfile(fullfile(test_repo, 'benchmark', 'baseline', 'acceptance_manifest.json'))
    expect_error(@() compare_to_baseline(reference_file), ...
        'ASTRO:MissingBaseline', 'missing acceptance manifest');
end
assert(compare_to_baseline(reference_file, reference_file));

% A normalized intermediate-only change leaves every final summary untouched.
candidate = rotate_sample(reference, 2, 1e-8);
save(candidate_file, '-struct', 'candidate');
assert(compare_to_baseline(candidate_file, reference_file));
candidate = rotate_sample(reference, 2, 0.1);
save(candidate_file, '-struct', 'candidate');
assert(~compare_to_baseline(candidate_file, reference_file));

% Two individually valid clocks can differ by more than the comparison
% tolerance. This verifies the cross-result clock gate independently.
candidate = reference;
candidate.t(end-1) = candidate.t(end-1) + eps(candidate.runtime);
save(candidate_file, '-struct', 'candidate');
assert(compare_to_baseline(candidate_file, candidate_file));
candidate.t(end-1) = reference.t(end-1) - eps(candidate.runtime);
save(mutated_reference_file, '-struct', 'candidate');
assert(compare_to_baseline(mutated_reference_file, mutated_reference_file));
assert(~compare_to_baseline(candidate_file, mutated_reference_file));

% All mutations are written outside accepted data. Catch only the expected
% error identifier so an unrelated exception cannot make a negative test pass.
invalid_cases = {'time_value', 'time_shift', 'time_order', 'time_count', ...
    'time_nan', 'trajectory_nan', 'trajectory_inf', 'shape', 'norm', ...
    'missing_field', 'schema', 'parameter_fields', 'parameter_nan', ...
    'final_summary', 'initial_state', 'final_state', 'empty_trajectory'};
for case_index = 1:numel(invalid_cases)
    case_name = invalid_cases{case_index};
    candidate = reference;
    switch case_name
        case 'time_value'
            candidate.t(2) = candidate.t(2) + 1e-15;
        case 'time_shift'
            candidate.t = candidate.t + 1e-15;
        case 'time_order'
            candidate.t([2 3]) = candidate.t([3 2]);
        case 'time_count'
            candidate.t(end) = [];
        case 'time_nan'
            candidate.t(2) = NaN;
        case 'trajectory_nan'
            candidate.mmy(1, 1, 2) = NaN;
        case 'trajectory_inf'
            candidate.mmz(1, 1, 2) = Inf;
        case 'shape'
            candidate.mmy = candidate.mmy(:, :, 1:end-1);
        case 'norm'
            candidate.mmx(:, :, 2) = 2*candidate.mmx(:, :, 2);
        case 'missing_field'
            candidate = rmfield(candidate, 't');
        case 'schema'
            candidate.benchmark_version = 'unsupported';
        case 'parameter_fields'
            candidate.parameter_snapshot = rmfield(candidate.parameter_snapshot, 'alp');
        case 'parameter_nan'
            candidate.parameter_snapshot.alp = NaN;
        case 'final_summary'
            candidate.avg_mx_final = candidate.avg_mx_final + 0.1;
        case 'initial_state'
            candidate.mx_init(1, 1) = candidate.mx_init(1, 1) + 0.1;
        case 'final_state'
            candidate.final_mx(1, 1) = candidate.final_mx(1, 1) + 0.1;
        case 'empty_trajectory'
            candidate.mmx = [];
    end
    save(candidate_file, '-struct', 'candidate');
    expect_error(@() compare_to_baseline(candidate_file, reference_file), ...
        'ASTRO:InvalidBenchmarkResult', case_name);
    save(mutated_reference_file, '-struct', 'candidate');
    expect_error(@() compare_to_baseline(reference_file, mutated_reference_file), ...
        'ASTRO:InvalidBenchmarkResult', ['baseline ' case_name]);
end

% Internally valid results with different recorded inputs must still fail.
incompatible_cases = {'parameters', 'terms', 'boundary', 'clock', ...
    'atom_mapping', 'initial_input'};
for case_index = 1:numel(incompatible_cases)
    candidate = reference;
    switch incompatible_cases{case_index}
        case 'parameters'
            candidate.parameter_snapshot.alp = 2*candidate.parameter_snapshot.alp;
        case 'terms'
            candidate.enabled_terms.DMI = ~candidate.enabled_terms.DMI;
        case 'boundary'
            candidate.bc = 1 - candidate.bc;
        case 'clock'
            candidate.tstep = candidate.tstep/2;
            candidate.gpusave = candidate.gpusave/2;
            candidate.runtime = candidate.runtime/2;
            candidate.t = candidate.t/2;
        case 'atom_mapping'
            gd = find(candidate.atomtype_ == 1, 1);
            tm = find(candidate.atomtype_ == 0, 1);
            candidate.atomtype_([gd tm]) = candidate.atomtype_([tm gd]);
        case 'initial_input'
            candidate = rotate_sample(candidate, 1, 0.1);
            candidate.mx_init = candidate.mmx(:, :, 1);
            candidate.my_init = candidate.mmy(:, :, 1);
    end
    save(candidate_file, '-struct', 'candidate');
    assert(~compare_to_baseline(candidate_file, reference_file), ...
        ['Incompatible input passed: ' incompatible_cases{case_index}]);
end

% Synthetic quick data exercises mode selection without creating an accepted
% quick reference or requiring a GPU. It is not a physics regression baseline.
quick = reference;
quick.benchmark_mode = 'quick';
quick.natomW = 3;
quick.natomL = 5;
input = load(fullfile(test_repo, 'benchmark', 'baseline', 'quick', ...
    'input', 'baseline_atomtype.mat'));
quick.atomtype_ = input.atomtype_;
[quick.mx_init, quick.my_init, quick.mz_init] = astro_initial_spin_state( ...
    quick.atomtype_, 3, 5, quick.parameter_snapshot.dwcalc);
for component = {'x', 'y', 'z'}
    axis_name = component{1};
    initial = quick.(['m' axis_name '_init']);
    quick.(['mm' axis_name]) = repmat(initial, 1, 1, numel(quick.t));
    quick.(['final_m' axis_name]) = initial;
    quick.(['avg_m' axis_name '_final']) = mean(initial(:));
end
norms = sqrt(quick.mx_init.^2 + quick.my_init.^2 + quick.mz_init.^2);
quick.spin_norm_min = min(norms(:));
quick.spin_norm_max = max(norms(:));
quick.spin_norm_mean = mean(norms(:));
quick.spin_norm_max_abs_error = max(abs(norms(:) - 1));
quick_file = fullfile(test_root, 'synthetic_quick.mat');
save(quick_file, '-struct', 'quick');
assert(compare_to_baseline(quick_file, quick_file));
assert(~compare_to_baseline(quick_file, reference_file));
assert(~compare_to_baseline(reference_file, quick_file));
quick_reference = fullfile(test_repo, 'benchmark', 'baseline', 'quick', ...
    'output', 'baseline_result.mat');
if ~isfile(quick_reference)
    expect_error(@() compare_to_baseline(quick_file), ...
        'ASTRO:MissingBaseline', 'missing quick reference');
end
missing_reference = fullfile(test_root, 'missing.mat');
expect_error(@() compare_to_baseline(reference_file, missing_reference), ...
    'ASTRO:MissingBaseline', 'missing explicit reference');
assert(~isfile(missing_reference));

quick_paths = benchmark_candidate_paths('quick');
current_paths = benchmark_candidate_paths('current');
assert(contains(quick_paths.root, fullfile('candidates', 'quick')));
assert(contains(current_paths.root, fullfile('candidates', 'current')));
assert(~strcmp(quick_paths.root, benchmark_candidate_paths('quick').root));
assert(~isfolder(quick_paths.root) && ~isfolder(current_paths.root));
custom_paths = benchmark_candidate_paths('quick', fullfile(test_root, 'fresh'));
assert(strcmp(custom_paths.output_file, ...
    fullfile(custom_paths.root, 'output', 'benchmark_result.mat')));
% Both callers may precheck the same missing destination; only one can claim it.
stale_paths = benchmark_candidate_paths('quick', custom_paths.root);
claimed = benchmark_claim_directory('quick', custom_paths.root);
assert(strcmp(claimed.root, stale_paths.root) && isfolder(claimed.root));
sentinel = fullfile(claimed.root, 'sentinel.txt');
fid = fopen(sentinel, 'w'); assert(fid >= 0); fprintf(fid, 'first owner'); fclose(fid);
sentinel_hash = file_sha256(sentinel);
expect_error(@() benchmark_claim_directory('quick', stale_paths.root), ...
    'ASTRO:BenchmarkOutputExists', 'stale precheck cannot claim another run');
assert(strcmp(file_sha256(sentinel), sentinel_hash));
protected_root = fullfile(test_repo, 'benchmark', 'baseline');
protected_paths = {protected_root, fullfile(protected_root, 'quick', 'new'), ...
    fullfile(protected_root, 'current', '..', 'new')};
for path_index = 1:numel(protected_paths)
    expect_error(@() benchmark_candidate_paths('quick', protected_paths{path_index}), ...
        'ASTRO:ProtectedBenchmarkPath', 'protected output path');
    expect_error(@() run_with_output(test_repo, protected_paths{path_index}), ...
        'ASTRO:ProtectedBenchmarkPath', 'runner protected output path');
end
expect_error(@() benchmark_candidate_paths('quick', test_root), ...
    'ASTRO:BenchmarkOutputExists', 'existing directory');
expect_error(@() run_with_output(test_repo, test_root), ...
    'ASTRO:BenchmarkOutputExists', 'runner existing directory');
expect_error(@() benchmark_candidate_paths('quick', candidate_file), ...
    'ASTRO:BenchmarkOutputExists', 'existing file');
assert(isequaln(load(candidate_file), candidate));

% Resolve filesystem aliases as well as lexical '..' components. Windows
% directory junctions do not require developer mode or administrator rights.
alias_root = fullfile(test_root, 'baseline_alias');
if ispc
    [alias_status, alias_message] = system(sprintf( ...
        'cmd /c mklink /J "%s" "%s"', alias_root, protected_root));
else
    [alias_status, alias_message] = system(sprintf( ...
        'ln -s "%s" "%s"', protected_root, alias_root));
end
assert(alias_status == 0, 'Could not create path-alias fixture: %s', alias_message);
expect_error(@() benchmark_candidate_paths('quick', fullfile(alias_root, 'new')), ...
    'ASTRO:ProtectedBenchmarkPath', 'baseline filesystem alias');

expect_error(@() run_without_input(test_repo, test_root), ...
    'ASTRO:MissingBenchmarkInput', 'runner missing fixed input');
assert(~isfolder(fullfile(test_root, 'missing_input_candidate')));

% Check the migration manifest and every original artifact byte-for-byte.
manifest = jsondecode(fileread(fullfile(protected_root, 'preservation_manifest.json')));
for path_index = 1:numel(manifest.artifacts)
    artifact = manifest.artifacts(path_index);
    original = fullfile(protected_root, artifact.legacy_path);
    migrated = fullfile(protected_root, artifact.mode_path);
    assert(strcmp(file_sha256(original), artifact.sha256), ...
        ['Original changed: ' artifact.legacy_path]);
    assert(strcmp(file_sha256(migrated), artifact.sha256), ...
        ['Migrated artifact changed: ' artifact.mode_path]);
end
fprintf('ASTRO benchmark checks passed: trajectory, clocks, inputs, paths, preservation.\n');
fprintf('Temporary test artifacts: %s\n', test_root);

function result = rotate_sample(result, sample, angle)
x = result.mmx(:, :, sample);
y = result.mmy(:, :, sample);
result.mmx(:, :, sample) = cos(angle)*x - sin(angle)*y;
result.mmy(:, :, sample) = sin(angle)*x + cos(angle)*y;
end

function expect_error(action, expected_identifier, case_name)
try
    action();
catch failure
    assert(strcmp(failure.identifier, expected_identifier), ...
        '%s raised %s instead of %s: %s', case_name, failure.identifier, ...
        expected_identifier, failure.message);
    fprintf('Rejected as expected: %s\n', case_name);
    return
end
error('Expected rejection did not occur: %s', case_name);
end

function run_with_output(repo, output_root)
benchmark_mode = 'quick';
benchmark_output_root = output_root;
run(fullfile(repo, 'benchmark', 'run_baseline_benchmark.m'));
end

function run_without_input(repo, test_root)
isolated_benchmark = fullfile(test_root, 'isolated_repo', 'benchmark');
mkdir(isolated_benchmark);
copyfile(fullfile(repo, 'benchmark', 'run_baseline_benchmark.m'), isolated_benchmark);
old_path = path;
cleanup = onCleanup(@() path(old_path));
benchmark_mode = 'quick';
benchmark_output_root = fullfile(test_root, 'missing_input_candidate');
run(fullfile(isolated_benchmark, 'run_baseline_benchmark.m'));
end

function digest = file_sha256(path)
fid = fopen(path, 'rb');
assert(fid >= 0, 'Cannot open artifact: %s', path);
cleanup = onCleanup(@() fclose(fid));
bytes = fread(fid, Inf, '*uint8');
hasher = java.security.MessageDigest.getInstance('SHA-256');
hasher.update(bytes);
digest = lower(reshape(dec2hex(typecast(hasher.digest(), 'uint8'), 2).', 1, []));
end
