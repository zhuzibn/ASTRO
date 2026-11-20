function paths = benchmark_candidate_paths(mode, output_root)
%BENCHMARK_CANDIDATE_PATHS Resolve a fresh destination outside accepted data.
if ~ismember(mode, {'quick', 'current'})
    error('ASTRO:InvalidBenchmarkMode', 'Mode must be quick or current.');
end
benchmark_dir = fileparts(mfilename('fullpath'));
if nargin < 2 || isempty(output_root)
    [~, run_name] = fileparts(tempname);
    output_root = fullfile(benchmark_dir, 'candidates', mode, run_name);
end
output_root = resolve_destination(char(output_root));
baseline_root = resolve_destination(fullfile(benchmark_dir, 'baseline'));
check_root = output_root;
check_baseline = baseline_root;
if ispc
    check_root = lower(check_root);
    check_baseline = lower(check_baseline);
end

if strcmp(check_root, check_baseline) || ...
        startsWith(check_root, [check_baseline filesep])
    error('ASTRO:ProtectedBenchmarkPath', ...
        'Candidate output cannot be inside accepted baselines: %s', output_root);
end
if exist(output_root, 'file') || exist(output_root, 'dir')
    error('ASTRO:BenchmarkOutputExists', ...
        'Choose a fresh candidate directory; destination exists: %s', output_root);
end
paths = struct('root', output_root, ...
    'output_dir', fullfile(output_root, 'output'), ...
    'figure_dir', fullfile(output_root, 'figures'), ...
    'metadata_file', fullfile(output_root, 'benchmark_metadata.md'), ...
    'output_file', fullfile(output_root, 'output', 'benchmark_result.mat'));
end

function resolved = resolve_destination(requested)
% toRealPath resolves Windows junctions as well as symbolic links. Resolve
% the existing ancestor because the candidate directory must not exist yet.
if ~java.io.File(requested).isAbsolute(),requested=fullfile(pwd,requested);end
ancestor = char(java.io.File(requested).getAbsolutePath());
suffix = '';
while ~isfolder(ancestor) && ~isfile(ancestor)
    [parent, name, extension] = fileparts(ancestor);
    if isempty(parent) || strcmp(parent, ancestor)
        error('ASTRO:InvalidBenchmarkPath', 'Cannot resolve destination: %s', requested);
    end
    suffix = fullfile([name extension], suffix);
    ancestor = parent;
end
real_path = java.io.File(ancestor).toPath().toRealPath( ...
    javaArray('java.nio.file.LinkOption', 0));
resolved = char(java.io.File(fullfile(char(real_path.toString()), suffix)).getCanonicalPath());
end
