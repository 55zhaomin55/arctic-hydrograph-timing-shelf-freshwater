function reproduce_processed_figure(sourceRelative,outputStem)
%REPRODUCE_PROCESSED_FIGURE Export a figure from a committed processed asset.
cfg=openresearch_config();
source=fullfile(cfg.processedRoot,sourceRelative);
target=fullfile(cfg.outputRoot,outputStem);
outDir=fileparts(target);if ~isfolder(outDir),mkdir(outDir);end
if endsWith(source,'.fig')
    assert(isfile(source),'Missing processed figure asset: %s',source);
    fig=openfig(source,'invisible');
else
    assert(isfile(source),'Missing processed image asset: %s',source);
    pixels=imread(source);fig=figure('Visible','off','Color','w');
    ax=axes(fig,'Position',[0 0 1 1]);image(ax,pixels);axis(ax,'image','off');
end
cleanup=onCleanup(@()close(fig)); %#ok<NASGU>
exportgraphics(fig,[target '.png'],'Resolution',600,'BackgroundColor','white');
if endsWith(source,'.fig')
    exportgraphics(fig,[target '.pdf'],'ContentType','vector','BackgroundColor','white');
end
end
