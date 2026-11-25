cfg = openresearch_config();
source = fullfile(cfg.processedOutputRoot,'Figure6','figure6_annual_original.csv');
target = fullfile(cfg.processedOutputRoot,'Supplementary','FigureS3');
calculate_figure_s3(source,target);
