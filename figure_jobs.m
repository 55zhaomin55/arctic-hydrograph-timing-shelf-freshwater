function jobs = figure_jobs(stage)
%FIGURE_JOBS Find one script per manuscript figure, in figure-number order.
repoRoot = fileparts(mfilename('fullpath'));
folder = fullfile(repoRoot,stage);
ids = [compose("Figure%d",1:11), compose("FigureS%d",1:2)];
for k = numel(ids):-1:1
    match = dir(fullfile(folder,ids(k) + "_*.m"));
    assert(isscalar(match),'Expected one %s script for %s.',stage,ids(k));
    jobs(k) = match;
end
end
