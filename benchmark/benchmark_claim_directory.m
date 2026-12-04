function paths = benchmark_claim_directory(mode, output_root)
%BENCHMARK_CLAIM_DIRECTORY Exclusively reserve one fresh benchmark directory.
% A successful path precheck alone does not grant ownership. mkdir on the final
% directory is the exclusive claim; a losing caller never writes inside it.
paths = benchmark_candidate_paths(mode, output_root);
parent = fileparts(paths.root);
if ~isfolder(parent)
    [ok, message] = mkdir(parent);
    assert(ok, 'ASTRO:InvalidBenchmarkPath', '%s', message);
end
assert(java.io.File(paths.root).mkdir(), 'ASTRO:BenchmarkOutputExists', ...
    'Could not exclusively claim a fresh candidate directory: %s', paths.root);
end
