function reproduce_processed_figure(relativeStem)
%REPRODUCE_PROCESSED_FIGURE Render the plot data and layout saved by MATLAB.
cfg = openresearch_config();
source = fullfile(cfg.processedRoot,[relativeStem '.fig']);
target = fullfile(cfg.outputRoot,relativeStem);
assert(isfile(source),'Missing processed figure data: %s',source);
outDir = fileparts(target);
if ~isfolder(outDir)
    mkdir(outDir);
end
fig = openfig(source,'new','invisible');
cleanup = onCleanup(@() close(fig)); %#ok<NASGU>
exportgraphics(fig,[target '.png'],'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,[target '.pdf'],'ContentType','vector','BackgroundColor','white');
end
