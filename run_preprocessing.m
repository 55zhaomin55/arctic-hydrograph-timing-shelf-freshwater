function run_preprocessing()
%RUN_PREPROCESSING Regenerate processed products from locally held raw data.
repoRoot=fileparts(mfilename('fullpath'));
addpath(repoRoot);
assert(validate_setup(),'Setup is incomplete. See DATA.md.');
jobs=figure_jobs('preprocessing');
for k=1:numel(jobs)
    fprintf('\nPreprocessing with %s\n',jobs(k).name);
    run_isolated(fullfile(jobs(k).folder,jobs(k).name));
end
end

function run_isolated(scriptPath)
run(scriptPath);
end
