cfg = openresearch_config();
source = fullfile(cfg.processedRoot,'Figure6','figure6_annual_original.csv');
target = fullfile(cfg.outputRoot,'Supplementary','FigureS3');
calculate_figure_s3(source,target);
