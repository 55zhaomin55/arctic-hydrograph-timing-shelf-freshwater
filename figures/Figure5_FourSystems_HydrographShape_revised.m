cfg=openresearch_config();source=fullfile('Figure5','Figure5.fig');
if ~isfile(fullfile(cfg.processedRoot,source)),source=fullfile('Figure5','Figure5.png');end
reproduce_processed_figure(source,fullfile('Figure5','Figure5'));
