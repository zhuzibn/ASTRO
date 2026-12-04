function passed = compare_to_baseline(future_result_file, baseline_file)
%COMPARE_TO_BASELINE Compare all saved states and times with a mode reference.
%
%   addpath('benchmark')
%   assert(compare_to_baseline('path/to/future_result.mat'))
% An optional MAT reference supports candidate repeats or legacy comparisons.
% An optional reference directory verifies a separately supplied manifest set.
% Invalid data or a missing reference raises an error; differences return false.

if nargin < 1 || isempty(future_result_file)
    error('Provide the path to a future benchmark result MAT-file.');
end
if ~exist(future_result_file, 'file')
    error('Future result does not exist: %s', future_result_file);
end

tol_avg_spin = 1e-8;
tol_spin_array = 1e-6;
tol_spin_norm = 1e-8;
future = load(future_result_file);
[future_final_average, future_norm_stats] = validate_result( ...
    future, 'Candidate', tol_avg_spin, tol_spin_norm);
reference_inputs = [];
if nargin < 2 || isempty(baseline_file)
    [baseline_file, reference_inputs] = benchmark_read_reference(future.benchmark_mode);
elseif isfolder(baseline_file)
    [baseline_file, reference_inputs] = benchmark_read_reference(future.benchmark_mode, baseline_file);
end
if ~isfile(baseline_file)
    error('ASTRO:MissingBaseline', ...
        'No accepted %s reference at %s. Candidate runs do not create baselines.', ...
        future.benchmark_mode, baseline_file);
end
baseline = load(baseline_file);
[baseline_final_average, baseline_norm_stats] = validate_result( ...
    baseline, 'Baseline', tol_avg_spin, tol_spin_norm);

input_fields = {'benchmark_version', 'benchmark_mode', 'natomW', 'natomL', ...
    'd', 'tstep', 'gpusave', 'gpurun_number', 'runtime', 'savetstep', ...
    'bc', 'rk4', 'compositionn', 'seed_used', 'enabled_terms', ...
    'parameter_snapshot', 'atomtype_', 'mx_init', 'my_init', 'mz_init'};
inputs_match = true;
if ~isempty(reference_inputs)
    inputs_match = isequal(reference_inputs, benchmark_result_inputs(future));
elseif isfield(future, 'production_provenance') && isfield(baseline, 'production_provenance')
    inputs_match = isequal(benchmark_result_inputs(baseline), benchmark_result_inputs(future));
else
    fprintf('Explicit legacy comparison: full inputs absent; only legacy recorded fields are gated.\n');
end
if ~inputs_match
    fprintf('Incompatible complete benchmark inputs.\n');
end
for index = 1:numel(input_fields)
    name = input_fields{index};
    if ~isequal(baseline.(name), future.(name))
        fprintf('Incompatible benchmark input: %s\n', name);
        inputs_match = false;
    end
end

sizes_match = isequal(size(baseline.mmx), size(future.mmx)) && ...
    isequal(size(baseline.mmy), size(future.mmy)) && ...
    isequal(size(baseline.mmz), size(future.mmz));
atomtype_matches = isequal(baseline.atomtype_, future.atomtype_);
average_difference = future_final_average - baseline_final_average;
max_average_difference = max(abs(average_difference));

final_spin_array_l2 = NaN;
final_spin_array_max_abs = Inf;
trajectory_max_abs = Inf;
if sizes_match
    dx = future.mmx - baseline.mmx;
    dy = future.mmy - baseline.mmy;
    dz = future.mmz - baseline.mmz;
    final_dx = dx(:, :, end);
    final_dy = dy(:, :, end);
    final_dz = dz(:, :, end);
    final_spin_array_l2 = sqrt(norm(final_dx(:))^2 + ...
        norm(final_dy(:))^2 + norm(final_dz(:))^2);
    final_spin_array_max_abs = max([abs(final_dx(:)); ...
        abs(final_dy(:)); abs(final_dz(:))]);
    trajectory_max_abs = max([abs(dx(:)); abs(dy(:)); abs(dz(:))]);
end

norm_stats_difference = future_norm_stats - baseline_norm_stats;
max_norm_stats_difference = max(abs(norm_stats_difference));

time_max_abs = Inf;
if numel(baseline.t) == numel(future.t)
    time_max_abs = max(abs(future.t(:) - baseline.t(:)));
end
tol_time = eps(baseline.runtime);
passed = inputs_match && sizes_match && atomtype_matches && ...
    time_max_abs <= tol_time && trajectory_max_abs <= tol_spin_array && ...
    max_average_difference <= tol_avg_spin && ...
    final_spin_array_max_abs <= tol_spin_array && ...
    max_norm_stats_difference <= tol_spin_norm;

fprintf('Reference: %s\n', baseline_file);
fprintf('Recorded inputs match: %d\n', inputs_match);
fprintf('Array sizes match: %d\n', sizes_match);
fprintf('atomtype_ matches exactly: %d\n', atomtype_matches);
fprintf('Final average difference [mx my mz]: [% .6e % .6e % .6e]\n', ...
    average_difference);
fprintf('Final spin-array L2 difference: %.6e\n', final_spin_array_l2);
fprintf('Final spin-array maximum absolute difference: %.6e\n', ...
    final_spin_array_max_abs);
fprintf('Full saved trajectory maximum absolute difference: %.6e\n', ...
    trajectory_max_abs);
fprintf('Saved timestamp maximum absolute difference: %.6e s (tol %.6e s)\n', ...
    time_max_abs, tol_time);
fprintf(['Spin norm statistic difference [min max mean max_abs_error]: ' ...
    '[% .6e % .6e % .6e % .6e]\n'], norm_stats_difference);
fprintf('Tolerances: avg=%.1e, array=%.1e, norm=%.1e\n', ...
    tol_avg_spin, tol_spin_array, tol_spin_norm);
fprintf('PASS: %d\n', passed);
end

function [average, norm_stats] = validate_result(result, label, tol_avg, tol_norm)
required = {'benchmark_version', 'benchmark_mode', 'natomW', 'natomL', ...
    'd', 'tstep', 'gpusave', 'gpurun_number', 'runtime', 'savetstep', ...
    'bc', 'rk4', 'compositionn', 'seed_used', 'enabled_terms', ...
    'parameter_snapshot', 'atomtype_', 'mx_init', 'my_init', 'mz_init', ...
    'mmx', 'mmy', 'mmz', 't', 'final_mx', 'final_my', 'final_mz', ...
    'avg_mx_final', 'avg_my_final', 'avg_mz_final', 'spin_norm_min', ...
    'spin_norm_max', 'spin_norm_mean', 'spin_norm_max_abs_error'};
missing = required(~isfield(result, required));
require(isempty(missing), label, ['Missing fields: ' strjoin(missing, ', ')]);
require(isequal(result.benchmark_version, '1.0'), label, ...
    'Unsupported benchmark_version.');
require(ischar(result.benchmark_mode) && ...
    ismember(result.benchmark_mode, {'quick', 'current'}), label, ...
    'benchmark_mode must be quick or current.');

scalar_fields = {'natomW', 'natomL', 'd', 'tstep', 'gpusave', ...
    'gpurun_number', 'runtime', 'savetstep', 'bc', 'rk4', 'compositionn', ...
    'seed_used', 'avg_mx_final', 'avg_my_final', 'avg_mz_final', ...
    'spin_norm_min', 'spin_norm_max', 'spin_norm_mean', 'spin_norm_max_abs_error'};
for index = 1:numel(scalar_fields)
    name = scalar_fields{index};
    require(finite_numeric(result.(name)) && isscalar(result.(name)), ...
        label, [name ' must be a finite real scalar.']);
end
positive_integers = [result.natomW, result.natomL, result.gpurun_number, ...
    result.savetstep];
require(all(positive_integers > 0 & positive_integers == fix(positive_integers)), ...
    label, 'Dimensions and step counts must be positive integers.');
require(all([result.d, result.tstep, result.gpusave, result.runtime] > 0), ...
    label, 'Length and time settings must be positive.');
require(ismember(result.bc, [0 1]) && result.rk4 == 1 && ...
    result.compositionn >= 0 && result.compositionn <= 1, label, ...
    'Invalid boundary, solver, or composition setting.');

parameter_fields = {'Ksim', 'Jgdgd', 'Jfefe', 'Jfegd', 'gTM', 'gRE', ...
    'musRE', 'musTM', 'Dsim', 'alp', 'T', 'Hext', 'jcSOT', 'jcSTT', ...
    'thetaSH', 'etaSTT', 'psjSHE', 'psjSTT', 'dwcalc'};
term_fields = {'exchange', 'anisotropy', 'DMI', 'external_field_nonzero', ...
    'thermal', 'dipole', 'SOT_DLT', 'SOT_FLT', 'STT_DLT', 'STT_FLT', 'fixed_edge'};
validate_snapshot(result.parameter_snapshot, parameter_fields, false, label);
validate_snapshot(result.enabled_terms, term_fields, true, label);

shape = [result.natomW result.natomL];
require(finite_numeric(result.atomtype_) && isequal(size(result.atomtype_), shape) && ...
    all(result.atomtype_(:) == 0 | result.atomtype_(:) == 1) && ...
    nnz(result.atomtype_ == 1) == round(prod(shape)*result.compositionn), ...
    label, 'Atom distribution does not match dimensions, values, or composition.');
components = {'x', 'y', 'z'};
saved_count = size(result.mmx, 3);
average = zeros(1, 3);
norm_squared = zeros(size(result.mmx));
for index = 1:3
    component = components{index};
    trajectory = result.(['mm' component]);
    initial = result.(['m' component '_init']);
    final = result.(['final_m' component]);
    require(finite_numeric(trajectory) && ...
        isequal(size(trajectory), [shape saved_count]) && saved_count >= 2, ...
        label, ['Invalid trajectory shape or values: mm' component]);
    require(finite_numeric(initial) && isequal(size(initial), shape) && ...
        isequal(initial, trajectory(:, :, 1)), label, ...
        ['Initial state disagrees with first saved state: ' component]);
    require(finite_numeric(final) && isequal(size(final), shape) && ...
        isequal(final, trajectory(:, :, end)), label, ...
        ['Final state disagrees with last saved state: ' component]);
    average(index) = mean(final(:));
    norm_squared = norm_squared + trajectory.^2;
end
norms = sqrt(norm_squared);
require(all(isfinite(norms(:))) && max(abs(norms(:) - 1)) <= tol_norm, ...
    label, 'Spin normalization fails in the saved trajectory.');
final_norm = norms(:, :, end);
norm_stats = [min(final_norm(:)), max(final_norm(:)), mean(final_norm(:)), ...
    max(abs(final_norm(:) - 1))];
stored_average = [result.avg_mx_final result.avg_my_final result.avg_mz_final];
stored_norm = [result.spin_norm_min result.spin_norm_max result.spin_norm_mean ...
    result.spin_norm_max_abs_error];
require(max(abs(average - stored_average)) <= tol_avg && ...
    max(abs(norm_stats - stored_norm)) <= tol_norm, label, ...
    'Saved summaries disagree with the raw trajectory.');

time_tolerance = eps(result.runtime);
total_steps = round(result.runtime/result.tstep);
chunk_steps = round(result.gpusave/result.tstep);
require(abs(result.runtime - result.gpurun_number*result.gpusave) <= time_tolerance && ...
    abs(total_steps*result.tstep - result.runtime) <= time_tolerance && ...
    abs(chunk_steps*result.tstep - result.gpusave) <= time_tolerance && ...
    mod(chunk_steps, result.savetstep) == 0 && ...
    mod(total_steps, result.savetstep) == 0 && ...
    saved_count == total_steps/result.savetstep + 1, label, ...
    'Time settings disagree with saved trajectory depth.');
require(finite_numeric(result.t) && isvector(result.t) && ...
    numel(result.t) == saved_count, label, 'Invalid timestamp vector.');
expected_time = (0:result.savetstep:total_steps)*result.tstep;
require(result.t(1) == 0 && all(diff(result.t(:)) > 0) && ...
    max(abs(result.t(:) - expected_time(:))) <= time_tolerance, label, ...
    'Saved timestamps disagree with the integration sampling grid.');
end

function validate_snapshot(snapshot, fields, flags, label)
require(isstruct(snapshot) && isscalar(snapshot) && ...
    isequal(sort(fieldnames(snapshot)), sort(fields(:))), label, ...
    'Invalid parameter_snapshot or enabled_terms fields.');
for index = 1:numel(fields)
    name = fields{index};
    value = snapshot.(name);
    if flags
        valid = (isnumeric(value) || islogical(value)) && isscalar(value) && ...
            isreal(value) && ismember(value, [0 1]);
    else
        valid = finite_numeric(value);
        if ismember(name, {'Hext', 'psjSHE', 'psjSTT'})
            valid = valid && isequal(size(value), [1 3]);
        else
            valid = valid && isscalar(value);
        end
    end
    require(valid, label, ['Invalid snapshot value: ' name]);
end
end

function valid = finite_numeric(value)
valid = isnumeric(value) && isreal(value) && ~isempty(value) && ...
    all(isfinite(value(:)));
end

function require(condition, label, message)
if ~condition
    error('ASTRO:InvalidBenchmarkResult', '%s: %s', label, message);
end
end
