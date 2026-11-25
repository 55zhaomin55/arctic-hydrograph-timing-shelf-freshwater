%% FIGURE 4 | KOLYMA CASE: COMPARABLE VOLUME, DISTINCT HYDROGRAPHS
% standalone original-data calculation and figure.
% Panels: (a) daily discharge May-Aug; (b) monthly fractions May-Aug.
% Original ArcticGRO MAT only. No earlier Figure/STEP/CSV files are read.
% Does NOT infer that hydrograph shape caused the ocean response.
clear; clc; close all;

%% 1. Paths and fixed definitions
cfg = openresearch_config();
OUT = fullfile(cfg.processedOutputRoot,'Figure4');
if ~isfolder(OUT), mkdir(OUT); end
RIVER = cfg.riverMat;
assert(isfile(RIVER),'Original ArcticGRO MAT missing: %s',RIVER);
CASE_YEARS = [2019 2022];
RIVER_COLUMN = 3;                       % checked against original river_names
MONTHS = 5:8;
BLUE   = [48 107 149]/255;
ORANGE = [200 113 76]/255;
INK    = [41 52 61]/255;
GRID   = [217 225 229]/255;

%% 2. Read original daily and monthly river information
D = load(RIVER,'years','date_ymd','discharge', ...
    'monthly_volume_km3','monthly_coverage','river_names');
req = {'years','date_ymd','discharge','monthly_volume_km3','monthly_coverage','river_names'};
assert(all(isfield(D,req)), 'Original ArcticGRO MAT is missing required variables.');
expectedNames = ["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"];
assert(isequal(lower(strip(string(D.river_names(:)))),lower(expectedNames)), ...
    'ArcticGRO river ordering does not match the expected six rivers.');
assert(size(D.discharge,2)==6 && size(D.monthly_volume_km3,2)==12, ...
    'Unexpected original ArcticGRO array dimensions.');
DATES = datetime(double(D.date_ymd(:,1)),double(D.date_ymd(:,2)), ...
    double(D.date_ymd(:,3)));
assert(size(D.discharge,1)==numel(DATES),'Daily dates and discharge rows mismatch.');

DAYS = 123;                                % May 1 to Aug 31, both years
DAILY = nan(DAYS,2);
VOLUME = nan(4,2);
FRACTION = nan(4,2);
TOTAL = nan(2,1);
TIMING_CENTROID = nan(2,1);
for k=1:2
    yr = CASE_YEARS(k);
    t0 = datetime(yr,5,1); t1 = datetime(yr,9,1);
    ids = find(DATES>=t0 & DATES<t1);
    [selectedDates,ord] = sort(DATES(ids));
    expectedDates = (t0:days(1):t1-days(1))';
    assert(numel(ids)==DAYS && isequal(selectedDates(:),expectedDates(:)), ...
        'Kolyma original daily time series incomplete for %d.',yr);
    daily = double(D.discharge(ids(ord),RIVER_COLUMN));
    assert(all(isfinite(daily) & daily>=0),'Invalid daily Kolyma values in %d.',yr);
    DAILY(:,k) = daily(:);
    yrIdx = find(double(D.years(:))==yr);
    assert(numel(yrIdx)==1,'Missing/duplicate annual index for %d.',yr);
    volume = reshape(double(D.monthly_volume_km3(yrIdx,MONTHS,RIVER_COLUMN)),4,1);
    coverage = reshape(double(D.monthly_coverage(yrIdx,MONTHS,RIVER_COLUMN)),4,1);
    assert(all(isfinite(volume)) && all(volume>=0) && ...
           all(isfinite(coverage)) && all(coverage>=1-1e-6), ...
           'Invalid/incomplete original monthly ArcticGRO in %d.',yr);
    VOLUME(:,k) = volume;
    TOTAL(k) = sum(volume);
    assert(TOTAL(k)>0,'Nonpositive freshwater input total.');
    FRACTION(:,k) = volume/TOTAL(k);
    TIMING_CENTROID(k) = sum((1:4)'.*FRACTION(:,k));
end
TVD = .5*sum(abs(FRACTION(:,1)-FRACTION(:,2)));
relativeDifference = 100*abs(diff(TOTAL))/mean(TOTAL);

%% 3. Export audited numeric inputs
monthName = ["May";"Jun";"Jul";"Aug"];
MT = table(monthName,VOLUME(:,1),VOLUME(:,2),FRACTION(:,1),FRACTION(:,2), ...
    'VariableNames',{'Month','Q2019_km3','Q2022_km3', ...
    'Fraction2019','Fraction2022'});
writetable(MT,fullfile(OUT,'Figure4_monthly_fractions.csv'));
DT = table((1:DAYS)',selectedDate(CASE_YEARS(1),DAYS), ...
    DAILY(:,1),DAILY(:,2), ...
    'VariableNames',{'DayIndex','MonthDay','Discharge2019_m3s','Discharge2022_m3s'});
writetable(DT,fullfile(OUT,'Figure4_daily_hydrograph.csv'));
ST = table(CASE_YEARS(:),TOTAL,TIMING_CENTROID, ...
    'VariableNames',{'Year','MayAugQ_km3','Centroid_MonthIndex'});
writetable(ST,fullfile(OUT,'Figure4_case_summary.csv'));

%% 4. The Cryosphere-style two-panel layout
% Final full-width page size; data and calculations above remain unchanged.
fig = figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[2 2 17.8 8.6]);
axA=axes('Parent',fig,'Position',[.105 .22 .405 .67]);
axB=axes('Parent',fig,'Position',[.645 .22 .255 .67]);
styleAx(axA,INK,GRID); styleAx(axB,INK,GRID);
hold(axA,'on');hold(axB,'on');

h2019 = plot(axA,1:DAYS,DAILY(:,1),'-','Color',BLUE,'LineWidth',1.45);
h2022 = plot(axA,1:DAYS,DAILY(:,2),'-','Color',ORANGE,'LineWidth',1.45);
text(axA,.4,.9,'Kolyma River','Units','normalized', ...
    'HorizontalAlignment','center','VerticalAlignment','top', ...
    'FontName','Arial','FontSize',8.2,'Color',INK);
set(axA,'XTick',[1 32 62 93], ...
    'XTickLabel',{'May','Jun','Jul','Aug'});
xlim(axA,[1 DAYS]);
yTop = max(30000,ceil(max(DAILY(:))/5000)*5000);
ylim(axA,[0 yTop]);yticks(axA,0:5000:yTop);
axA.YAxis.Exponent = 0;
ytickformat(axA,'%.0f');
ylabel(axA,'Daily discharge (m^3 s^{-1})','FontName','Arial','FontSize',8.2);
lg=legend(axA,[h2019 h2022],{'2019','2022'}, ...
    'Location','northeast','Box','off','FontName','Arial','FontSize',7.5);
lg.AutoUpdate='off';

x = (1:4)';
bar2019=bar(axB,x-.19,FRACTION(:,1),.37, ...
    'FaceColor',BLUE,'EdgeColor','none');
bar2022=bar(axB,x+.19,FRACTION(:,2),.37, ...
    'FaceColor',ORANGE,'EdgeColor','none');
set(axB,'XTick',1:4,'XTickLabel',{'May','Jun','Jul','Aug'});
xlim(axB,[.45 4.55]);
ylim(axB,[0 max(.60,ceil(max(FRACTION(:))*10+1)/10)]);
ylabel(axB,'Fraction of May–August input','FontName','Arial','FontSize',8.2);
text(axB,.52,.94,sprintf('TVD = %.3f',TVD),'Units','normalized', ...
    'HorizontalAlignment','center','VerticalAlignment','top', ...
    'FontName','Arial','FontSize',8.2,'Color',INK);
bar2019.Annotation.LegendInformation.IconDisplayStyle='off';
bar2022.Annotation.LegendInformation.IconDisplayStyle='off';

panelTag(axA,'(a)',INK);panelTag(axB,'(b)',INK);
drawnow;
exportgraphics(fig,fullfile(OUT,'Figure4.png'),'Resolution',600, ...
    'BackgroundColor','white');
exportgraphics(fig,fullfile(OUT,'Figure4.pdf'),'ContentType','vector', ...
    'BackgroundColor','white');
savefig(fig,fullfile(OUT,'Figure4.fig'));

fid=fopen(fullfile(OUT,'Figure4_statistics.txt'),'w');
assert(fid>=0,'Cannot write Figure 4 statistics.');
fprintf(fid,'System: Kolyma-East Siberian\n');
fprintf(fid,'May-Aug Q 2019: %.6f km3\n',TOTAL(1));
fprintf(fid,'May-Aug Q 2022: %.6f km3\n',TOTAL(2));
fprintf(fid,'Q relative difference (mean denominator): %.4f %%\n',relativeDifference);
fprintf(fid,'Monthly distribution TVD: %.6f\n',TVD);
fprintf(fid,'May-Aug centroid 2019/2022: %.6f / %.6f month index\n', ...
    TIMING_CENTROID(1),TIMING_CENTROID(2));
fprintf(fid,'Data: original ArcticGRO daily and monthly river MAT.\n');
fclose(fid);
fprintf('Figure 4 complete. Q difference = %.2f%%, TVD = %.3f\n', ...
    relativeDifference,TVD);

%% Local helper functions
function t = selectedDate(year,numDays)
    d = (datetime(year,5,1):days(1):datetime(year,9,1)-days(1))';
    assert(numel(d)==numDays,'Unexpected time window');
    t = string(d,'MM-dd');
end
function styleAx(ax,ink,gridCol)
    set(ax,'FontName','Arial','FontSize',8.1,'LineWidth',.75, ...
        'TickDir','out','Box','off','XColor',ink,'YColor',ink, ...
        'GridColor',gridCol,'GridAlpha',.38,'Layer','top');
    grid(ax,'on');
end
function panelTag(ax,label,ink)
    text(ax,0,1.035,label,'Units','normalized', ...
        'FontName','Arial','FontSize',10.5,'FontWeight','bold', ...
        'Color',ink,'VerticalAlignment','bottom','Clipping','off');
end
