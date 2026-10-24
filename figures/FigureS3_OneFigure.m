cfg=openresearch_config();source=fullfile('Supplementary','FigureS3','FigureS3_Robustness.fig');
if ~isfile(fullfile(cfg.processedRoot,source)),source=fullfile('Supplementary','FigureS3','FigureS3_Robustness.png');end
reproduce_processed_figure(source,fullfile('Supplementary','FigureS3','FigureS3_Robustness'));
