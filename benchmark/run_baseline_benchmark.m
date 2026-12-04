% Reproducible regression candidate for the current ASTRO simulation path.
%
% Quick mode (default):
%   run('benchmark/run_baseline_benchmark.m')
%
% Current-size mode:
%   benchmark_mode = 'current';
%   run('benchmark/run_baseline_benchmark.m')

if ~exist('benchmark_mode', 'var')
    benchmark_mode = 'quick';
end
benchmark_mode = lower(char(benchmark_mode));
if ~ismember(benchmark_mode, {'current', 'quick'})
    error('benchmark_mode must be ''current'' or ''quick''.');
end

benchmark_version = '1.0';
benchmark_script = mfilename('fullpath');
benchmark_dir = fileparts(benchmark_script);
repo_root = fileparts(benchmark_dir);
addpath(benchmark_dir);
input_dir = fullfile(benchmark_dir, 'baseline', benchmark_mode, 'input');
if exist('benchmark_output_root', 'var') && ~isempty(benchmark_output_root)
    benchmark_paths = benchmark_candidate_paths(benchmark_mode, benchmark_output_root);
else
    benchmark_paths = benchmark_candidate_paths(benchmark_mode);
end
output_dir = benchmark_paths.output_dir;
figure_dir = benchmark_paths.figure_dir;
metadata_file = benchmark_paths.metadata_file;
output_file = benchmark_paths.output_file;
addpath(repo_root);
astro_defaults = astro_default_config();

if strcmp(benchmark_mode, 'current')
    natomW = astro_defaults.natomW;
    natomL = astro_defaults.natomL;
else
    natomW = 3;
    natomL = 5;
end
atomtype_file = fullfile(input_dir, 'baseline_atomtype.mat');
if ~isfile(atomtype_file)
    error('ASTRO:MissingBenchmarkInput', ...
        'Accepted fixed input is missing; restore it explicitly: %s', atomtype_file);
end
fixed_input = load(atomtype_file);
required_input = {'atomtype_', 'natomW', 'natomL', 'compositionn', 'seed_used'};
if ~all(isfield(fixed_input, required_input)) || ...
        fixed_input.natomW ~= natomW || fixed_input.natomL ~= natomL || ...
        fixed_input.compositionn ~= astro_defaults.compositionn
    error('ASTRO:InvalidBenchmarkInput', ...
        'Fixed atom distribution metadata does not match benchmark mode.');
end
astro_validate_atom_distribution(fixed_input.atomtype_, natomW, natomL, ...
    astro_defaults.compositionn);
benchmark_paths = benchmark_claim_directory(benchmark_mode, benchmark_paths.root);
mkdir(output_dir);
mkdir(figure_dir);

git_commit = benchmark_command_output(sprintf('git -C "%s" rev-parse HEAD', repo_root));
git_branch = benchmark_command_output(sprintf('git -C "%s" branch --show-current', repo_root));
matlab_version = version;
timestamp = char(datetime('now', 'TimeZone', 'local', ...
    'Format', 'yyyy-MM-dd HH:mm:ss Z'));
operating_system = system_dependent('getos');
if strcmp(benchmark_mode, 'quick')
    exact_command = 'run(''benchmark/run_baseline_benchmark.m'')';
else
    exact_command = sprintf( ...
        'benchmark_mode=''%s''; run(''benchmark/run_baseline_benchmark.m'')', ...
        benchmark_mode);
end
if exist('benchmark_output_root', 'var') && ~isempty(benchmark_output_root)
    escaped_output_root = strrep(benchmark_output_root, '''', '''''');
    exact_command = sprintf('benchmark_output_root=''%s''; %s', ...
        escaped_output_root, exact_command);
end

gpu_info = struct('available', false, 'name', '', 'compute_capability', '', ...
    'driver_version', '', 'toolkit_version', NaN, ...
    'total_memory_bytes', NaN);
try
    selected_gpu = gpuDevice;
    gpu_info.available = true;
    gpu_info.name = selected_gpu.Name;
    gpu_info.compute_capability = selected_gpu.ComputeCapability;
    gpu_info.driver_version = selected_gpu.GraphicsDriverVersion;
    gpu_info.toolkit_version = selected_gpu.ToolkitVersion;
    gpu_info.total_memory_bytes = selected_gpu.TotalMemory;
catch gpu_error
    gpu_info.error = gpu_error.message;
end

benchmark_ran = false;
benchmark_elapsed_seconds = NaN;
benchmark_warning = '';
benchmark_write_metadata(metadata_file, false, benchmark_elapsed_seconds, ...
    benchmark_warning, benchmark_mode, timestamp, git_commit, git_branch, ...
    matlab_version, gpu_info, operating_system, exact_command, natomW, ...
    natomL, atomtype_file, output_file, figure_dir);

try
    if ~gpu_info.available
        error(['No compatible MATLAB GPU is available. The current ASTRO ' ...
            'solver path requires gpuArray support.']);
    end

    % The production API owns validation, initialization and integration.
    benchmark_config=astro_defaults;
    benchmark_config.natomW=natomW;benchmark_config.natomL=natomL;
    benchmark_config.atom_distribution=fixed_input.atomtype_;
    benchmark_config.rng_seed=104729;
    [~,benchmark_effective]=astro_validate_config(benchmark_config);
    benchmark_fields=fieldnames(benchmark_effective);
    for benchmark_index=1:numel(benchmark_fields)
        benchmark_name=benchmark_fields{benchmark_index};
        eval([benchmark_name '=benchmark_effective.(benchmark_name);']);
    end
    seed_used=fixed_input.seed_used;

    enabled_terms = struct( ...
        'exchange', true, ...
        'anisotropy', true, ...
        'DMI', logical(DMIenable), ...
        'external_field_nonzero', any(Hext ~= 0), ...
        'thermal', logical(thermalenable), ...
        'dipole', logical(dipolemode), ...
        'SOT_DLT', logical(SOT_DLT), ...
        'SOT_FLT', logical(SOT_FLT), ...
        'STT_DLT', logical(STT_DLT), ...
        'STT_FLT', logical(STT_FLT), ...
        'fixed_edge', logical(enablefixedge));
    parameter_snapshot = struct( ...
        'Ksim', Ksim, 'Jgdgd', Jgdgd, 'Jfefe', Jfefe, ...
        'Jfegd', Jfegd, 'gTM', gTM, 'gRE', gRE, ...
        'musRE', musRE, 'musTM', musTM, 'Dsim', Dsim, ...
        'alp', alp, 'T', T, 'Hext', Hext, 'jcSOT', jcSOT, ...
        'jcSTT', jcSTT, 'thetaSH', thetaSH, 'etaSTT', etaSTT, ...
        'psjSHE', psjSHE, 'psjSTT', psjSTT, 'dwcalc', dwcalc);

    production_result=astro_run(benchmark_config,'');
    mmx=production_result.trajectory.mx;mmy=production_result.trajectory.my;
    mmz=production_result.trajectory.mz;t=production_result.trajectory.t;
    atomtype_=production_result.atom_distribution.atomtype_;
    mx_init=production_result.initial_state.mx;my_init=production_result.initial_state.my;
    mz_init=production_result.initial_state.mz;
    production_provenance=production_result.provenance;
    production_provenance.requested_configuration=production_result.requested_configuration;
    production_provenance.effective_configuration=production_result.effective_configuration;
    production_provenance.units=production_result.units;
    production_provenance.solver=production_result.solver;
    production_provenance.benchmark_input=struct('path',astro_resolve_path(atomtype_file), ...
        'sha256',astro_sha256(atomtype_file));
    benchmark_elapsed_seconds=production_provenance.integration_seconds;
    benchmark_ran=true;

    final_mx = mmx(:, :, end);
    final_my = mmy(:, :, end);
    final_mz = mmz(:, :, end);
    final_spin_norm = sqrt(final_mx.^2 + final_my.^2 + final_mz.^2);
    spin_norm_min = min(final_spin_norm(:));
    spin_norm_max = max(final_spin_norm(:));
    spin_norm_mean = mean(final_spin_norm(:));
    spin_norm_max_abs_error = max(abs(final_spin_norm(:) - 1));
    avg_mx_time = squeeze(mean(mean(mmx, 1), 2));
    avg_my_time = squeeze(mean(mean(mmy, 1), 2));
    avg_mz_time = squeeze(mean(mean(mmz, 1), 2));
    avg_mx_final = avg_mx_time(end);
    avg_my_final = avg_my_time(end);
    avg_mz_final = avg_mz_time(end);
    array_size = size(mmx);
    gd_site_count = nnz(atomtype_ == 1);
    tm_site_count = nnz(atomtype_ == 0);
    [avg_gd_spin_time, avg_tm_spin_time] = benchmark_sublattice_averages( ...
        mmx, mmy, mmz, atomtype_);

    save(output_file, 'benchmark_version', 'benchmark_mode', 'git_commit', ...
        'git_branch', 'matlab_version', 'gpu_info', 'timestamp', ...
        'operating_system', 'natomW', 'natomL', 'd', 'tstep', ...
        'gpusave', 'gpurun_number', 'runtime', 'savetstep', 'bc', 'rk4', ...
        'compositionn', 'seed_used', 'atomtype_', 'mx_init', 'my_init', ...
        'mz_init', 'mmx', 'mmy', 'mmz', 't', 'final_mx', 'final_my', ...
        'final_mz', 'spin_norm_min', 'spin_norm_max', 'spin_norm_mean', ...
        'spin_norm_max_abs_error', 'avg_mx_time', 'avg_my_time', ...
        'avg_mz_time', 'avg_mx_final', 'avg_my_final', 'avg_mz_final', ...
        'enabled_terms', 'parameter_snapshot', 'benchmark_elapsed_seconds', ...
        'array_size', 'gd_site_count', 'tm_site_count', ...
        'avg_gd_spin_time', 'avg_tm_spin_time', 'production_provenance');

    benchmark_create_figures(figure_dir, atomtype_, mx_init, my_init, ...
        mz_init, final_mx, final_my, final_mz, t, avg_mx_time, ...
        avg_my_time, avg_mz_time, final_spin_norm);
    benchmark_write_metadata(metadata_file, benchmark_ran, ...
        benchmark_elapsed_seconds, benchmark_warning, benchmark_mode, ...
        timestamp, git_commit, git_branch, matlab_version, gpu_info, ...
        operating_system, exact_command, natomW, natomL, atomtype_file, ...
        output_file, figure_dir);
    fprintf('ASTRO %s candidate completed in %.6f seconds.\n', ...
        benchmark_mode, benchmark_elapsed_seconds);
    fprintf('Result: %s\n', output_file);
catch benchmark_error
    benchmark_warning = benchmark_error.message;
    benchmark_write_metadata(metadata_file, false, benchmark_elapsed_seconds, ...
        benchmark_warning, benchmark_mode, timestamp, git_commit, git_branch, ...
        matlab_version, gpu_info, operating_system, exact_command, natomW, ...
        natomL, atomtype_file, output_file, figure_dir);
    rethrow(benchmark_error);
end

function text = benchmark_command_output(command)
[status, text] = system(command);
text = strtrim(text);
if status ~= 0
    text = 'unavailable';
end
end

function [gd_average, tm_average] = benchmark_sublattice_averages( ...
        mmx, mmy, mmz, atomtype_)
saved_count = size(mmx, 3);
gd_average = NaN(saved_count, 3);
tm_average = NaN(saved_count, 3);
gd_mask = atomtype_ == 1;
tm_mask = atomtype_ == 0;
for saved_index = 1:saved_count
    mx_slice = mmx(:, :, saved_index);
    my_slice = mmy(:, :, saved_index);
    mz_slice = mmz(:, :, saved_index);
    if any(gd_mask(:))
        gd_average(saved_index, :) = [mean(mx_slice(gd_mask)), ...
            mean(my_slice(gd_mask)), mean(mz_slice(gd_mask))];
    end
    if any(tm_mask(:))
        tm_average(saved_index, :) = [mean(mx_slice(tm_mask)), ...
            mean(my_slice(tm_mask)), mean(mz_slice(tm_mask))];
    end
end
end

function benchmark_create_figures(figure_dir, atomtype_, mx_init, ...
        my_init, mz_init, final_mx, final_my, final_mz, t, avg_mx_time, ...
        avg_my_time, avg_mz_time, final_spin_norm)
benchmark_matrix_figure(atomtype_, 'Atom type (1=RE/Gd, 0=TM/FeCo)', ...
    fullfile(figure_dir, 'atomtype_matrix.png'), [0, 1]);
benchmark_matrix_figure(mz_init, 'Initial m_z', ...
    fullfile(figure_dir, 'initial_mz.png'), [-1, 1]);
benchmark_matrix_figure(final_mz, 'Final m_z', ...
    fullfile(figure_dir, 'final_mz.png'), [-1, 1]);

fig = figure('Visible', 'off', 'Color', 'white');
plot(t*1e12, avg_mx_time, 'LineWidth', 1.5);
hold on;
plot(t*1e12, avg_my_time, 'LineWidth', 1.5);
plot(t*1e12, avg_mz_time, 'LineWidth', 1.5);
xlabel('Time (ps)');
ylabel('Average spin component');
legend('m_x', 'm_y', 'm_z', 'Location', 'best');
grid on;
title('Average spin versus saved time');
exportgraphics(fig, fullfile(figure_dir, 'average_spin_vs_time.png'), ...
    'Resolution', 150);
close(fig);

fig = figure('Visible', 'off', 'Color', 'white');
histogram(final_spin_norm(:), 40);
xlabel('Final spin norm');
ylabel('Site count');
grid on;
title('Final spin norm distribution');
exportgraphics(fig, fullfile(figure_dir, 'spin_norm_histogram.png'), ...
    'Resolution', 150);
close(fig);

% Keep these variables referenced to make the figure API explicit.
assert(isequal(size(mx_init), size(my_init)));
assert(isequal(size(final_mx), size(final_my)));
end

function benchmark_matrix_figure(matrix, plot_title, file_path, limits)
fig = figure('Visible', 'off', 'Color', 'white');
% flipud maps physical length to x and reverses width relative to MATLAB rows.
imagesc(1:size(matrix, 2), 1:size(matrix, 1), flipud(matrix));
axis image;
set(gca, 'YDir', 'normal');
xlabel('Length index L');
ylabel('Width index W (reversed from matrix row order)');
title(plot_title);
colorbar;
clim(limits);
exportgraphics(fig, file_path, 'Resolution', 150);
close(fig);
end

function benchmark_write_metadata(file_path, benchmark_ran, elapsed, ...
        warning_text, mode, timestamp, commit, branch, matlab_version, ...
        gpu_info, operating_system, exact_command, natomW, natomL, ...
        atomtype_file, output_file, figure_dir)
fid = fopen(file_path, 'w');
if fid < 0
    error('Could not write metadata file: %s', file_path);
end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, '# ASTRO Candidate Metadata\n\n');
fprintf(fid, '- Benchmark date/time: `%s`\n', timestamp);
fprintf(fid, '- Git commit: `%s`\n', commit);
fprintf(fid, '- Git branch: `%s`\n', branch);
fprintf(fid, '- MATLAB version: `%s`\n', matlab_version);
fprintf(fid, '- GPU available: `%d`\n', gpu_info.available);
fprintf(fid, '- GPU: `%s`\n', gpu_info.name);
fprintf(fid, '- GPU compute capability: `%s`\n', gpu_info.compute_capability);
fprintf(fid, '- GPU driver: `%s`\n', gpu_info.driver_version);
fprintf(fid, '- CUDA toolkit version reported by MATLAB: `%.4f`\n', ...
    gpu_info.toolkit_version);
fprintf(fid, '- Operating system: `%s`\n', operating_system);
fprintf(fid, '- Benchmark mode: `%s`\n', mode);
fprintf(fid, '- Exact MATLAB expression: `%s`\n', exact_command);
fprintf(fid, '- Lattice size: `%d x %d` (W x L)\n', natomW, natomL);
fprintf(fid, '- Lattice constant: `0.4e-9 m`\n');
fprintf(fid, ['- Time settings: `tstep=2e-16 s`, `gpusave=1e-12 s`, ' ...
    '`gpurun_number=2`, `runtime=2e-12 s`, `savetstep=100`\n']);
fprintf(fid, '- Composition: `compositionn=0.1` (10%% RE/Gd)\n');
fprintf(fid, '- Fixed atom distribution: `%s`\n', atomtype_file);
fprintf(fid, ['- Enabled: exchange, anisotropy, DMI, SOT damping-like ' ...
    'torque\n']);
fprintf(fid, ['- Disabled/zero: thermal, dipole, SOT field-like, both STT ' ...
    'terms, fixed edges, external field\n']);
fprintf(fid, '- Result file: `%s`\n', output_file);
fprintf(fid, '- Figure directory: `%s`\n', figure_dir);
fprintf(fid, '- Benchmark actually ran: `%d`\n', benchmark_ran);
if benchmark_ran
    fprintf(fid, '- Solver runtime: `%.6f seconds`\n', elapsed);
else
    fprintf(fid, '- Solver runtime: unavailable\n');
end
if isempty(warning_text)
    fprintf(fid, '- Warnings: none recorded\n');
else
    fprintf(fid, '- Warnings/errors: `%s`\n', strrep(warning_text, '`', ''''));
end
fprintf(fid, '- Missing quantities: energy is not computed by current ASTRO output.\n');
fprintf(fid, '\n## Deviations From `main.m`\n\n');
fprintf(fid, '- The runner calls `astro_run` with explicit fixed inputs; `main` remains a default caller.\n');
fprintf(fid, '- The API preserves the random draw before fixed-site replacement and uses the same initializer.\n');
fprintf(fid, '- The API executes the shared integrator and unchanged field/torque mathematics.\n');
fprintf(fid, ['- It saves an explicit benchmark MAT-file instead of the root-level ' ...
    '`final.mat`; no `final.mat` is required or overwritten.\n']);
fprintf(fid, ['- Quick mode changes only lattice size from `20 x 30` to `3 x 5`; ' ...
    'all listed physics and time settings remain unchanged.\n']);
fprintf(fid, '\n## Interpretation\n\n');
fprintf(fid, ['This is a regression candidate for current code behavior. It is not ' ...
    'a proof or full validation of the physics.\n']);
end
