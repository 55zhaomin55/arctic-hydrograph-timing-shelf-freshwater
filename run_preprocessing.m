function run_preprocessing()
%RUN_PREPROCESSING Regenerate processed products from locally held raw data.
repoRoot=fileparts(mfilename('fullpath'));
oldOutput=getenv('OPENRESEARCH_OUTPUT_ROOT');
cleanup=onCleanup(@()setenv('OPENRESEARCH_OUTPUT_ROOT',oldOutput)); %#ok<NASGU>
setenv('OPENRESEARCH_OUTPUT_ROOT',fullfile(repoRoot,'data','processed'));
addpath(repoRoot,fullfile(repoRoot,'preprocessing'));
assert(validate_setup(),'Raw inputs are incomplete; see DATA.md.');
jobs=dir(fullfile(repoRoot,'preprocessing','Figure*.m'));
[~,order]=sort({jobs.name});jobs=jobs(order);
for k=1:numel(jobs)
    fprintf('\nPreprocessing with %s\n',jobs(k).name);
    run_isolated(fullfile(jobs(k).folder,jobs(k).name));
end
end

function run_isolated(scriptPath)
run(scriptPath);
end
