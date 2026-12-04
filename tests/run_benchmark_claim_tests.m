% Optional CPU concurrency check; requires Parallel Computing Toolbox.
test_repo=fileparts(fileparts(mfilename('fullpath')));
cd(test_repo);
addpath(pwd, fullfile(pwd,'benchmark'));
race_parent=tempname;mkdir(race_parent);
race_root=fullfile(race_parent,'shared');
assert(~isfolder(race_root));
pool=parpool('Processes',2);
cleanup=onCleanup(@() delete(pool));
spmd(2)
    benchmark_candidate_paths('quick',race_root);
    labBarrier;
    try
        claimed=benchmark_claim_directory('quick',race_root);
        fid=fopen(fullfile(claimed.root,'sentinel.txt'),'w');
        assert(fid>=0);fprintf(fid,'owner %d',labindex);fclose(fid);
        outcome='claimed';
    catch failure
        outcome=failure.identifier;
    end
end
outcomes={outcome{1},outcome{2}};
assert(nnz(strcmp(outcomes,'claimed'))==1);
assert(nnz(strcmp(outcomes,'ASTRO:BenchmarkOutputExists'))==1);
winner=find(strcmp(outcomes,'claimed'));
assert(strcmp(fileread(fullfile(race_root,'sentinel.txt')),sprintf('owner %d',winner)));
fprintf('CLAIM_RACE_PASS: %s, %s; only winner %d wrote the sentinel.\n',outcomes{:},winner);
