%% FIGURE 4 | KOLYMA: SIMILAR SEASONAL VOLUME, CONTRASTING DAILY HYDROGRAPHS
% Publication-ready two-panel figure for the Arctic river-shelf manuscript.
% (a) Daily Kolyma discharge, May-August 2019 and 2022.
% (b) Monthly fractions of the May-August discharge volume.
%
% DATA POLICY
% - Uses the same Phase-2 unified daily ArcticGRO discharge.mat as Figures 3 and 5.
% - River order is checked explicitly: Mackenzie, Yukon, Kolyma, Lena, Yenisei, Ob.
% - No interpolation, rescaling, or cached Figure/CSV data are used.
% - A complete 123-day May-August sequence is required for each case year.
% - The selected pair is 2019-2022: Q difference 0.891%, monthly TVD 0.1413,
%   daily TVD 0.1768 (values are recalculated from the source file).
% - The figure describes hydrograph contrasts; it does not infer causation.
%
% MATLAB R2020b+; output: 600-dpi PNG only.
% Figure styling update: full integer y-axis labels (no scientific exponent);
% volume summary sits above the panels; year legend remains inside panel (a).

clear; clc; close all;

%% 1. Paths and fixed settings
cfg = openresearch_config();
OUT  = cfg.processedOutputRoot;
if ~isfolder(OUT), mkdir(OUT); end
RIVER = cfg.dailyDischargeMat;
assert(isfile(RIVER),'Unified daily discharge.mat not found: %s',RIVER);

CASE_YEARS = [2019 2022];
KOLYMA_COL = 3;                  % Mackenzie, Yukon, Kolyma, Lena, Yenisei, Ob
MONTHS = 5:8;
N_DAYS = 123;
MONTH_NAMES = {'May','June','July','August'};

C.blue   = [48 107 149]/255;
C.orange = [200 113 76]/255;
C.ink    = [42 52 61]/255;
C.muted  = [103 115 125]/255;
C.grid   = [218 225 229]/255;
C.zero   = [180 188 193]/255;

%% 2. Read the unified daily discharge source
D = load(RIVER,'date','discharge','river_names');
assert(all(isfield(D,{'date','discharge','river_names'})), ...
    'discharge.mat must contain date, discharge, and river_names.');
expectedNames = ["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"];
actualNames = lower(strip(string(D.river_names(:))));
assert(isequal(actualNames,lower(expectedNames)), ...
    'Unexpected river ordering in unified discharge.mat.');

if isdatetime(D.date)
    dateDaily = dateshift(D.date(:),'start','day');
else
    dateDaily = dateshift(datetime(double(D.date(:)), ...
        'ConvertFrom','datenum'),'start','day');
end
Qdaily = double(D.discharge);
assert(size(Qdaily,1)==numel(dateDaily) && size(Qdaily,2)==6, ...
    'Expected daily discharge dimensions [records x 6 rivers].');
assert(all(~isnat(dateDaily)) && all(diff(dateDaily)>days(0)), ...
    'Daily dates contain invalid values, duplicates, or are not increasing.');

%% 3. Extract the two complete daily hydrographs and derive all metrics
DAILY = nan(N_DAYS,2);
DAILY_FRAC = nan(N_DAYS,2);
MONTHLY_VOLUME = nan(4,2);
MONTHLY_FRAC = nan(4,2);
TOTAL_KM3 = nan(2,1);
PEAK_Q = nan(2,1);
PEAK_DAY = nan(2,1);
DAILY_CENTROID = nan(2,1);

for k = 1:2
    yy = CASE_YEARS(k);
    expectedDates = (datetime(yy,5,1):days(1):datetime(yy,8,31))';
    [tf,loc] = ismember(expectedDates,dateDaily);
    assert(numel(expectedDates)==N_DAYS && all(tf), ...
        'Incomplete May-August daily date sequence for Kolyma in %d.',yy);
    q = Qdaily(loc,KOLYMA_COL);
    assert(all(isfinite(q) & q>=0), ...
        'Missing or invalid Kolyma daily discharge in %d.',yy);
    DAILY(:,k) = q;

    for im = 1:4
        inMonth = month(expectedDates)==MONTHS(im);
        MONTHLY_VOLUME(im,k) = sum(q(inMonth))*86400/1e9;
    end
    TOTAL_KM3(k) = sum(MONTHLY_VOLUME(:,k));
    assert(TOTAL_KM3(k)>0,'Non-positive May-August volume in %d.',yy);
    MONTHLY_FRAC(:,k) = MONTHLY_VOLUME(:,k)/TOTAL_KM3(k);
    DAILY_FRAC(:,k) = q/sum(q);
    DAILY_CENTROID(k) = sum((1:N_DAYS)'.*DAILY_FRAC(:,k));
    [PEAK_Q(k),PEAK_DAY(k)] = max(q);
end

relativeDifference = 100*abs(diff(TOTAL_KM3))/mean(TOTAL_KM3);
monthlyTVD = 0.5*sum(abs(MONTHLY_FRAC(:,1)-MONTHLY_FRAC(:,2)));
dailyTVD = 0.5*sum(abs(DAILY_FRAC(:,1)-DAILY_FRAC(:,2)));
monthlyCentroid = sum((1:4)'.*MONTHLY_FRAC,1)';
monthlyCentroidDifference = abs(diff(monthlyCentroid));
dailyCentroidDifference = abs(diff(DAILY_CENTROID));

fprintf('\nKolyma %d-%d, unified discharge source\n',CASE_YEARS(1),CASE_YEARS(2));
fprintf('May-August volume: %.6f vs %.6f km^3; relative difference = %.3f%%\n', ...
    TOTAL_KM3(1),TOTAL_KM3(2),relativeDifference);
fprintf('Monthly TVD = %.4f; daily TVD = %.4f\n',monthlyTVD,dailyTVD);
fprintf('Monthly centroid difference = %.4f month-index units; daily centroid difference = %.3f days\n', ...
    monthlyCentroidDifference,dailyCentroidDifference);
fprintf('Daily peaks: %.0f vs %.0f m^3 s^-1\n',PEAK_Q(1),PEAK_Q(2));

% The following checks guard against accidentally using a different source/version.
if abs(TOTAL_KM3(1)-69.969053)>0.02 || abs(TOTAL_KM3(2)-70.595194)>0.02
    warning(['Recalculated Kolyma volumes differ from the uploaded candidate-pair audit. ' ...
        'Check the local unified discharge.mat version before accepting the figure.']);
end

%% 4. Publication-style two-panel layout

fig = figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[2 2 18.0 9.7]);
axA = axes('Parent',fig,'Position',[0.095 0.16 0.485 0.72]);
axB = axes('Parent',fig,'Position',[0.685 0.16 0.245 0.72]);
styleAxes(axA,C); styleAxes(axB,C);
hold(axA,'on'); hold(axB,'on');

%% (a) Daily hydrographs
h1 = plot(axA,1:N_DAYS,DAILY(:,1),'-','Color',C.blue,'LineWidth',1.75);
h2 = plot(axA,1:N_DAYS,DAILY(:,2),'-','Color',C.orange,'LineWidth',1.75);

% Mark the daily maxima without adding labels that would clutter the curves.
plot(axA,PEAK_DAY(1),PEAK_Q(1),'o','MarkerSize',5.5, ...
    'MarkerFaceColor','w','MarkerEdgeColor',C.blue,'LineWidth',1.25);
plot(axA,PEAK_DAY(2),PEAK_Q(2),'o','MarkerSize',5.5, ...
    'MarkerFaceColor','w','MarkerEdgeColor',C.orange,'LineWidth',1.25);

% Subtle month separators; daily curves remain the dominant visual layer.
for xb = [31.5 61.5 92.5]
    xline(axA,xb,':','Color',C.grid,'LineWidth',0.8,'HandleVisibility','off');
end
set(axA,'XLim',[1 N_DAYS],'XTick',[1 32 62 93], ...
    'XTickLabel',{'May','Jun','Jul','Aug'});
yTop = max(30000,ceil(max(DAILY(:))/5000)*5000);
yTicks = 0:5000:yTop;
set(axA,'YLim',[0 yTop],'YTick',yTicks, ...
    'YTickLabel',arrayfun(@(v)sprintf('%.0f',v),yTicks,'UniformOutput',false));
axA.YAxis.Exponent = 0;  % show 0, 5000, ..., 30000; never use x10^4
ylabel(axA,'Daily discharge (m^3/s)','FontName','Arial','FontSize',8.6);
xlabel(axA,'Month','FontName','Arial','FontSize',8.6);

% Keep the year key inside the open upper-right part of panel (a).
lg = legend(axA,[h1 h2],{'2019','2022'},'Location','northeast', ...
    'Orientation','horizontal','Box','off','FontName','Arial','FontSize',7.8);
lg.AutoUpdate = 'off';

% Put the volume summary inside panel (a), not as a separate line above the figure.
text(axA,0.4,0.65,sprintf('Q: %.2f vs %.2f km^3', ...
    TOTAL_KM3(1),TOTAL_KM3(2)), ...
    'Units','normalized','HorizontalAlignment','left','VerticalAlignment','top', ...
    'FontName','Arial','FontSize',7.9,'Color',C.ink, ...
    'BackgroundColor','w','Margin',0.6);
text(axA,0.4,0.59,sprintf('Relative difference = %.2f%%',relativeDifference), ...
    'Units','normalized','HorizontalAlignment','left','VerticalAlignment','top', ...
    'FontName','Arial','FontSize',7.9,'Color',C.ink, ...
    'BackgroundColor','w','Margin',0.6);

%% (b) Monthly discharge fractions
x = 1:4;
barWidth = 0.34;
bar(axB,x-barWidth/2,MONTHLY_FRAC(:,1),barWidth, ...
    'FaceColor',C.blue,'EdgeColor','none','FaceAlpha',0.95);
bar(axB,x+barWidth/2,MONTHLY_FRAC(:,2),barWidth, ...
    'FaceColor',C.orange,'EdgeColor','none','FaceAlpha',0.95);
set(axB,'XTick',x,'XTickLabel',{'May','Jun','Jul','Aug'}, ...
    'XLim',[0.45 4.55],'YLim',[0 0.62],'YTick',0:0.1:0.6);
ylabel(axB,'Fraction of May-August input','FontName','Arial','FontSize',8.6);
xlabel(axB,'Month','FontName','Arial','FontSize',8.6);
text(axB,0.50,0.965,sprintf('Monthly TVD = %.3f',monthlyTVD), ...
    'Units','normalized','HorizontalAlignment','center','VerticalAlignment','top', ...
    'FontName','Arial','FontSize',8.0,'FontWeight','bold','Color',C.ink);
% text(axB,0.50,0.905,sprintf('Daily TVD = %.3f',dailyTVD), ...
%     'Units','normalized','HorizontalAlignment','center','VerticalAlignment','top', ...
%     'FontName','Arial','FontSize',7.5,'Color',C.muted);

panelTag(axA,'(a)',C.ink);
panelTag(axB,'(b)',C.ink);
drawnow;
exportgraphics(fig,fullfile(OUT,'Figure4.png'),'Resolution',600, ...
    'BackgroundColor','white');

figureDataDir = fullfile(cfg.processedOutputRoot,'Figure4');
if ~isfolder(figureDataDir), mkdir(figureDataDir); end
savefig(fig,fullfile(figureDataDir,'Figure4.fig'));


fprintf('\nFigure 4 saved: %s\n',fullfile(OUT,'Figure4.png'));

%% Local functions
function styleAxes(ax,C)
    set(ax,'FontName','Arial','FontSize',8.0,'LineWidth',0.8, ...
        'TickDir','out','Box','off','XColor',C.ink,'YColor',C.ink, ...
        'GridColor',C.grid,'GridAlpha',0.48,'Layer','top');
    grid(ax,'on');
    ax.XMinorGrid = 'off';
    ax.YMinorGrid = 'off';
end

function panelTag(ax,label,ink)
    text(ax,0,1.035,label,'Units','normalized','Clipping','off', ...
        'FontName','Arial','FontSize',10.5,'FontWeight','bold', ...
        'Color',ink,'VerticalAlignment','bottom');
end
