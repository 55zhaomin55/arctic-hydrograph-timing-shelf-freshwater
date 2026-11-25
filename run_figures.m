function run_figures()
%RUN_FIGURES Render manuscript figures from the packaged processed inputs.
repoRoot = fileparts(mfilename('fullpath'));
addpath(repoRoot);
jobs = figure_jobs('figures');
for k = 1:numel(jobs)
    fprintf('Reproducing %s\n',jobs(k).name);
    run(fullfile(jobs(k).folder,jobs(k).name));
end
end
