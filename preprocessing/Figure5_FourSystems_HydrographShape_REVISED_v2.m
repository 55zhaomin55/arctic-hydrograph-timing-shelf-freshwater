%% FIGURE 5 | REGIONAL DIFFERENCES IN DAILY HYDROGRAPH SHAPE
% Publication-ready three-panel figure for the Arctic river-shelf manuscript.
% (a) Pairwise differences in normalized daily hydrograph shape (daily TVD).
% (b) Pairwise absolute difference in daily temporal centroid (days).
% (c) Monthly discharge fractions: unique-year mean and interannual IQR.
%
% DATA AND MATCHING POLICY
% - Uses the same Phase-2 unified daily ArcticGRO discharge.mat as Figures 3 and 4.
% - Uses original ESA CCI v5.5 September NetCDFs only to reproduce the same
%   valid-year and matched-pair cohort as Figure 3.
% - May-August Q matching: relative difference <=5% (mean denominator).
% - Paired years are no more than 10 years apart and must pass the Figure 3
%   September SSS coverage rules; >=12 coincident valid pixels are required.
% - Pairs can share years and are NOT independent samples. Pair distributions
%   are descriptive; no p-values or independent-sample tests are applied.
% - Panel (c) uses unique years with complete May-August daily hydrology,
%   not duplicated matched pairs and not the ESA-qualified subset.
% - Kolyma 2019-2022 is highlighted to match Figure 4.
%
% Daily TVD and daily centroid are used for the pairwise panels because the
% daily hydrograph resolves timing more finely than four monthly bins.
% Monthly fractions remain in panel (c) to show the seasonal distribution.
%
% MATLAB R2020b+; M_Map is not required. NetCDF support is required.
% Output: 600-dpi PNG plus reproducibility CSV tables.
% Figure styling update: pair-count labels removed; system legend moved
% inside panel (c); explanatory annotation strip removed for a tighter layout.

clear; clc; close all;

%% 1. Paths and prespecified criteria
cfg = openresearch_config();
OUT = cfg.processedOutputRoot;
if ~isfolder(OUT), mkdir(OUT); end
RIVER = cfg.dailyDischargeMat;
ESA = cfg.esaDir;
assert(isfile(RIVER),'Unified daily discharge.mat missing: %s',RIVER);
assert(isfolder(ESA),'Original ESA CCI folder missing: %s',ESA);

YEAR = (2010:2023)'; NY = numel(YEAR); NS = 4; NM = 4;
MONTHS = 5:8; N_DAYS = 123;
REL_Q_MAX = 0.05; MAX_YEAR_GAP = 10;
RADIUS_KM = 450; STABLE_FRACTION = 0.60; MIN_PIX = 12; MIN_COVER = 0.45;
SYS = {'Mackenzie-Beaufort','Kolyma-East Siberian', ...
       'Lena-Laptev','Ob-Yenisei-Kara'};
SYS_DISPLAY = {'Mackenzie-Beaufort','Kolyma-East Siberian', ...
               'Lena-Laptev','Ob-Yenisei-Kara'};
GROUPS = {1,3,4,[5 6]};
MOUTH_LON = [-136.5 160 130 80 70];
MOUTH_LAT = [69.5 70 72 73 73];
CASE = [2019 2022];

COL = [48 107 149; 200 113 76; 100 150 135; 151 128 171]/255;
MARKERS = {'o','s','^','d'};
C.ink = [42 52 61]/255;
C.muted = [105 116 125]/255;
C.grid = [218 225 229]/255;

%% 2. Read unified daily discharge data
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
if any(diff(dateDaily)~=days(1))
    warning(['Daily date sequence contains gaps. Missing daily values are not ' ...
        'interpolated; incomplete year-system records are excluded.']);
end

%% 3. Build complete May-August daily hydrographs for four systems
% DailyQ: year x 123 days x system. Kara is Yenisei + Ob on each day.
DAILY_Q = nan(NY,N_DAYS,NS);
DAILY_FRAC = nan(NY,N_DAYS,NS);
MONTHLY_VOLUME = nan(NY,NM,NS);
SHARE = nan(NY,NM,NS);
Q_TOTAL = nan(NY,NS);
DAILY_CENTROID = nan(NY,NS);

for si = 1:NS
    for iy = 1:NY
        yy = YEAR(iy);
        expectedDates = (datetime(yy,5,1):days(1):datetime(yy,8,31))';
        [tf,loc] = ismember(expectedDates,dateDaily);
        if numel(expectedDates)~=N_DAYS || ~all(tf)
            continue;
        end
        raw = Qdaily(loc,GROUPS{si});
        if ~all(isfinite(raw(:)) & raw(:)>=0)
            continue;
        end
        qSystem = sum(raw,2);
        qTotal = sum(qSystem);
        if ~isfinite(qTotal) || qTotal<=0
            continue;
        end

        DAILY_Q(iy,:,si) = qSystem(:)';
        DAILY_FRAC(iy,:,si) = (qSystem/qTotal)';
        Q_TOTAL(iy,si) = qTotal*86400/1e9;
        DAILY_CENTROID(iy,si) = sum((1:N_DAYS)'.*(qSystem/qTotal));

        for im = 1:NM
            inMonth = month(expectedDates)==MONTHS(im);
            MONTHLY_VOLUME(iy,im,si) = sum(qSystem(inMonth))*86400/1e9;
        end
        SHARE(iy,:,si) = MONTHLY_VOLUME(iy,:,si)/Q_TOTAL(iy,si);
    end
end

%% 4. Reproduce Figure 3 September ESA CCI year eligibility
G = readSeptemberOriginal(ESA,YEAR,MOUTH_LON,MOUTH_LAT,RADIUS_KM);
S = double(G.sss);
np = size(S,1);
assert(np>0 && size(S,2)==NY,'Unexpected ESA CCI September array dimensions.');
REF = false(np,NS);
VALID = false(NY,NS);
ANN_SSS = nan(NY,NS);
PIXEL_CLIM = mean(S,2,'omitnan');

for si = 1:NS
    REF(:,si) = G.roi(:,si) & sum(isfinite(S),2)>=ceil(STABLE_FRACTION*NY);
    nRef = nnz(REF(:,si));
    assert(nRef>=MIN_PIX,'Too few persistent ESA CCI pixels for %s.',SYS{si});
    for iy = 1:NY
        ok = REF(:,si) & isfinite(S(:,iy)) & isfinite(PIXEL_CLIM);
        nValid = nnz(ok);
        VALID(iy,si) = nValid>=MIN_PIX && nValid/nRef>=MIN_COVER;
        if VALID(iy,si)
            ANN_SSS(iy,si) = mean(S(ok,iy)-PIXEL_CLIM(ok));
        end
    end
end

%% 5. Build Q-matched pairs using the same eligibility as Figure 3
% Pairwise statistics are descriptive because different pairs may share years.
varNames = {'SystemIndex','System','YearA','YearB','QA_km3','QB_km3', ...
    'RelativeQDiff','CommonSSSPixels','DailyTVD','DailyCentroidDiff_days', ...
    'MonthlyTVD','MonthlyCentroidDiff_months'};
varTypes = {'double','string','double','double','double','double', ...
    'double','double','double','double','double','double'};
PAIR = table('Size',[0 numel(varNames)],'VariableTypes',varTypes, ...
    'VariableNames',varNames);

for si = 1:NS
    for ia = 1:NY-1
        for ib = ia+1:NY
            if YEAR(ib)-YEAR(ia)>MAX_YEAR_GAP || ...
                    ~VALID(ia,si) || ~VALID(ib,si)
                continue;
            end
            if ~all(isfinite([Q_TOTAL(ia,si),Q_TOTAL(ib,si), ...
                    ANN_SSS(ia,si),ANN_SSS(ib,si)]))
                continue;
            end
            relQ = abs(Q_TOTAL(ib,si)-Q_TOTAL(ia,si))/ ...
                mean([Q_TOTAL(ia,si),Q_TOTAL(ib,si)]);
            if relQ>REL_Q_MAX
                continue;
            end
            commonPixels = REF(:,si) & isfinite(S(:,ia)) & isfinite(S(:,ib));
            nCommon = nnz(commonPixels);
            if nCommon<MIN_PIX
                continue;
            end

            fDailyA = reshape(DAILY_FRAC(ia,:,si),N_DAYS,1);
            fDailyB = reshape(DAILY_FRAC(ib,:,si),N_DAYS,1);
            fMonthA = reshape(SHARE(ia,:,si),NM,1);
            fMonthB = reshape(SHARE(ib,:,si),NM,1);
            if any(~isfinite([fDailyA;fDailyB;fMonthA;fMonthB]))
                continue;
            end
            dailyTVD = 0.5*sum(abs(fDailyA-fDailyB));
            dailyCentA = sum((1:N_DAYS)'.*fDailyA);
            dailyCentB = sum((1:N_DAYS)'.*fDailyB);
            dailyCentDiff = abs(dailyCentB-dailyCentA);
            monthlyTVD = 0.5*sum(abs(fMonthA-fMonthB));
            monthCentA = sum((1:NM)'.*fMonthA);
            monthCentB = sum((1:NM)'.*fMonthB);
            monthCentDiff = abs(monthCentB-monthCentA);

            newRow = table(si,string(SYS{si}),YEAR(ia),YEAR(ib), ...
                Q_TOTAL(ia,si),Q_TOTAL(ib,si),relQ,nCommon, ...
                dailyTVD,dailyCentDiff,monthlyTVD,monthCentDiff, ...
                'VariableNames',varNames);
            PAIR = [PAIR;newRow]; %#ok<AGROW>
        end
    end
end
assert(height(PAIR)>0,'No Q-matched pairs. Check discharge and ESA CCI inputs.');
% writetable(PAIR,fullfile(OUT,'Figure5_matched_shape_pairs.csv'));

%% 6. Summarize unique hydrologically complete years for monthly fractions
MEAN_SHARE = nan(NS,NM);
LOW_SHARE = nan(NS,NM);
HIGH_SHARE = nan(NS,NM);
N_YEARS = zeros(NS,1);
PAIRCOUNT = zeros(NS,1);
MED_DAILY_TVD = nan(NS,1);
MED_DAILY_CENT = nan(NS,1);

for si = 1:NS
    validYears = all(isfinite(SHARE(:,:,si)),2);
    N_YEARS(si) = nnz(validYears);
    assert(N_YEARS(si)>=8,'Too few complete hydrological years for %s.',SYS{si});
    for im = 1:NM
        vals = SHARE(validYears,im,si);
        MEAN_SHARE(si,im) = mean(vals);
        LOW_SHARE(si,im) = qLinear(vals,0.25);
        HIGH_SHARE(si,im) = qLinear(vals,0.75);
    end
    pp = PAIR(PAIR.SystemIndex==si,:);
    PAIRCOUNT(si) = height(pp);
    if ~isempty(pp)
        MED_DAILY_TVD(si) = median(pp.DailyTVD);
        MED_DAILY_CENT(si) = median(pp.DailyCentroidDiff_days);
    end
    fprintf('%-25s: %2d complete years, %2d matched pairs, median daily TVD %.3f, median centroid difference %.2f days\n', ...
        SYS{si},N_YEARS(si),PAIRCOUNT(si),MED_DAILY_TVD(si),MED_DAILY_CENT(si));
end

expectedPairCounts = [13;9;18;21];
if ~isequal(PAIRCOUNT,expectedPairCounts)
    warning(['Matched-pair counts differ from the Phase-2 reference [13 9 18 21]. ' ...
        'Check ESA CCI v5.5 files and the unified discharge source.']);
end

% Confirm the Figure 4 case is present and report its exact values.
caseRow = PAIR(PAIR.SystemIndex==2 & PAIR.YearA==CASE(1) & PAIR.YearB==CASE(2),:);
assert(height(caseRow)==1, ...
    'Kolyma 2019-2022 is not present in the ESA-qualified matched-pair cohort.');
fprintf('\nHighlighted Kolyma pair %d-%d: Q difference %.3f%%; daily TVD %.4f; daily centroid difference %.3f days; common SSS pixels %d.\n', ...
    CASE(1),CASE(2),caseRow.RelativeQDiff*100,caseRow.DailyTVD, ...
    caseRow.DailyCentroidDiff_days,caseRow.CommonSSSPixels);

%% 7. Export annual and summary tables for reproducibility
% annualRows = table();
% for si = 1:NS
%     newRows = table(repmat(string(SYS{si}),NY,1),YEAR,Q_TOTAL(:,si), ...
%         SHARE(:,1,si),SHARE(:,2,si),SHARE(:,3,si),SHARE(:,4,si), ...
%         DAILY_CENTROID(:,si),VALID(:,si), ...
%         'VariableNames',{'System','Year','MayAugQ_km3','MayShare', ...
%         'JuneShare','JulyShare','AugustShare','DailyCentroid_dayIndex', ...
%         'ESA_SeptemberValid'});
%     annualRows = [annualRows;newRows]; %#ok<AGROW>
% end
% writetable(annualRows,fullfile(OUT,'Figure5_annual_hydrograph_metrics.csv'));
%
% summaryRows = table(string(SYS(:)),N_YEARS,PAIRCOUNT,MED_DAILY_TVD,MED_DAILY_CENT, ...
%     'VariableNames',{'System','UniqueCompleteYears','MatchedPairs', ...
%     'MedianDailyTVD','MedianDailyCentroidDifference_days'});
% writetable(summaryRows,fullfile(OUT,'Figure5_system_summary.csv'));
%
% monthlyRows = table();
% monthLabels = ["May";"June";"July";"August"];
% for si = 1:NS
%     for im = 1:NM
%         newRow = table(string(SYS{si}),monthLabels(im),N_YEARS(si), ...
%             MEAN_SHARE(si,im),LOW_SHARE(si,im),HIGH_SHARE(si,im), ...
%             'VariableNames',{'System','Month','N_unique_years', ...
%             'MeanFraction','Q25','Q75'});
%         monthlyRows = [monthlyRows;newRow]; %#ok<AGROW>
%     end
% end
% writetable(monthlyRows,fullfile(OUT,'Figure5_monthly_fraction_summary.csv'));

%% 8. Publication-style three-panel layout
fig = figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[2 2 18.0 12.2]);
% Compact three-panel layout: no pair-count labels or annotation band.
axA = axes('Parent',fig,'Position',[0.105 0.625 0.355 0.285]);
axB = axes('Parent',fig,'Position',[0.595 0.625 0.305 0.285]);
axC = axes('Parent',fig,'Position',[0.105 0.135 0.795 0.345]);
for ax = [axA axB axC]
    styleAxes(ax,C);
    hold(ax,'on');
end

%% (a) Pairwise daily hydrograph-shape differences (TVD)
maxDailyTVD = max(PAIR.DailyTVD);
yTopA = max(0.20,ceil(maxDailyTVD*1.18/0.05)*0.05);
for si = 1:NS
    pp = PAIR(PAIR.SystemIndex==si,:);
    n = height(pp);
    if n==0, continue; end
    jitter = 0.085*sin((1:n)'*2.31+si*0.4);
    scatter(axA,si+jitter,pp.DailyTVD,30,MARKERS{si}, ...
        'MarkerFaceColor',COL(si,:),'MarkerEdgeColor','w', ...
        'LineWidth',0.45,'MarkerFaceAlpha',0.82);
    med = median(pp.DailyTVD);
    plot(axA,[si-0.22 si+0.22],[med med],'-', ...
        'Color',C.ink,'LineWidth',2.0);
end

% Highlight Kolyma 2019-2022 at the exact deterministic jitter position.
ppK = PAIR(PAIR.SystemIndex==2,:);
idxCaseK = find(ppK.YearA==CASE(1) & ppK.YearB==CASE(2));
assert(numel(idxCaseK)==1,'Highlighted Kolyma pair not found in Figure 5 cohort.');
xCase = 2+0.085*sin(idxCaseK*2.31+2*0.4);
scatter(axA,xCase,caseRow.DailyTVD,105,'o','MarkerFaceColor','none', ...
    'MarkerEdgeColor',C.ink,'LineWidth',1.35);

set(axA,'XTick',1:NS,'XTickLabel',{},'XLim',[0.52 NS+0.48], ...
    'YLim',[0 yTopA],'YTick',0:0.05:yTopA);
ylabel(axA,'TVD', ...
    'FontName','Arial','FontSize',7.9);
addTwoLineLabels(axA,C.ink);

%% (b) Pairwise daily temporal-centroid differences
maxCent = max(PAIR.DailyCentroidDiff_days);
yTopB = max(2,ceil(maxCent*1.18/2)*2);
for si = 1:NS
    pp = PAIR(PAIR.SystemIndex==si,:);
    n = height(pp);
    if n==0, continue; end
    jitter = 0.085*sin((1:n)'*2.31+si*0.4);
    scatter(axB,si+jitter,pp.DailyCentroidDiff_days,30,MARKERS{si}, ...
        'MarkerFaceColor',COL(si,:),'MarkerEdgeColor','w', ...
        'LineWidth',0.45,'MarkerFaceAlpha',0.82);
    med = median(pp.DailyCentroidDiff_days);
    plot(axB,[si-0.22 si+0.22],[med med],'-', ...
        'Color',C.ink,'LineWidth',2.0);
end
scatter(axB,xCase,caseRow.DailyCentroidDiff_days,105,'o', ...
    'MarkerFaceColor','none','MarkerEdgeColor',C.ink,'LineWidth',1.35);
set(axB,'XTick',1:NS,'XTickLabel',{},'XLim',[0.52 NS+0.48], ...
    'YLim',[0 yTopB]);
ylabel(axB,'Centroid difference (days)', ...
    'FontName','Arial','FontSize',7.9);
addTwoLineLabels(axB,C.ink);

%% (c) Monthly fractions: unique complete years, mean and interannual IQR
x = 1:NM;
hLine = gobjects(NS,1);
for si = 1:NS
    xx = [x fliplr(x)];
    yy = [LOW_SHARE(si,:) fliplr(HIGH_SHARE(si,:))];
    patch(axC,xx,yy,COL(si,:),'FaceAlpha',0.12, ...
        'EdgeColor','none','HandleVisibility','off');
end
for si = 1:NS
    hLine(si) = plot(axC,x,MEAN_SHARE(si,:),'-', ...
        'Color',COL(si,:),'LineWidth',1.65, ...
        'Marker',MARKERS{si},'MarkerSize',5.0, ...
        'MarkerFaceColor','w','MarkerEdgeColor',COL(si,:));
end
maxShare = max(HIGH_SHARE(:));
yTopC = max(0.60,ceil((maxShare+0.05)*10)/10);
set(axC,'XTick',1:4,'XTickLabel',{'May','June','July','August'}, ...
    'XLim',[0.88 4.12],'YLim',[0 yTopC], ...
    'YTick',0:0.1:yTopC);
ylabel(axC,'Monthly discharge fraction', ...
    'FontName','Arial','FontSize',8.1);
xlabel(axC,'Month','FontName','Arial','FontSize',8.1);

% Compact legend placed INSIDE the open upper-right area of panel (c).
% The plotted monthly fractions peak below this band, so the legend does
% not cover the data or require a separate annotation strip.
lgd = legend(axC,hLine,SYS_DISPLAY,'Location','northeast','NumColumns',2, ...
    'Orientation','horizontal','Box','off','FontName','Arial','FontSize',7.0);
lgd.AutoUpdate = 'off';

panelTag(axA,'(a)',C.ink);
panelTag(axB,'(b)',C.ink);
panelTag(axC,'(c)',C.ink);
drawnow;
exportgraphics(fig,fullfile(OUT,'Figure5.png'),'Resolution',600, ...
    'BackgroundColor','white');

figureDataDir = fullfile(cfg.processedOutputRoot,'Figure5');
if ~isfolder(figureDataDir), mkdir(figureDataDir); end
savefig(fig,fullfile(figureDataDir,'Figure5.fig'));
writetable(PAIR,fullfile(figureDataDir,'Figure5_PAIR.csv'));

fprintf('\nFigure 5 saved: %s\n',fullfile(OUT,'Figure5.png'));

%% Local helper functions
function G = readSeptemberOriginal(folder,years,mlon,mlat,radius)
    sample = dir(fullfile(folder,'2010','*-20100915-fv5.5.nc'));
    assert(numel(sample)==1, ...
        'Original ESA CCI v5.5 September 2010 sample missing or ambiguous.');
    f = fullfile(sample(1).folder,sample(1).name);
    lon = double(ncread(f,'lon'));
    lat = double(ncread(f,'lat'));
    assert(isequal(size(lon),size(lat)),'ESA CCI longitude/latitude mismatch.');
    [nx,ny] = size(lon);
    roi = false(nx,ny,4);
    for si = 1:3
        roi(:,:,si) = geoRadius(lon,lat,mlon(si),mlat(si),radius);
    end
    roi(:,:,4) = geoRadius(lon,lat,mlon(4),mlat(4),radius) | ...
                 geoRadius(lon,lat,mlon(5),mlat(5),radius);
    ids = find(any(roi,3) & isfinite(lon) & isfinite(lat));
    G.lon = lon(ids); G.lat = lat(ids);
    G.roi = false(numel(ids),4);
    for si = 1:4
        mask = roi(:,:,si);
        G.roi(:,si) = mask(ids);
    end
    G.sss = nan(numel(ids),numel(years),'single');
    for iy = 1:numel(years)
        yr = years(iy);
        ff = dir(fullfile(folder,sprintf('%04d',yr), ...
            sprintf('*-%04d0915-fv5.5.nc',yr)));
        if numel(ff)~=1
            warning('ESA CCI September %04d missing or ambiguous; year marked invalid.',yr);
            continue;
        end
        fn = fullfile(ff(1).folder,ff(1).name);
        tt = double(ncread(fn,'time'));
        dt = datetime(1970,1,1)+days(tt(1));
        assert(year(dt)==yr && month(dt)==9, ...
            'ESA CCI time coordinate does not match September %d.',yr);
        readVar = @(name) reshape(double(ncread(fn,name)),nx,ny);
        z = readVar('sss');
        q1 = readVar('sss_qc');
        q2 = readVar('isc_qc');
        q3 = readVar('lsc_qc');
        ok = isfinite(z) & z>=0 & z<=45 & q1==0 & q2==0 & q3==0;
        vals = z(ids);
        vals(~ok(ids)) = NaN;
        G.sss(:,iy) = single(vals);
        fprintf('ESA CCI September %d: %d valid ROI pixels read.\n', ...
            yr,nnz(isfinite(vals)));
    end
end

function mask = geoRadius(lon,lat,lon0,lat0,radiusKm)
    dlon = mod(lon-lon0+180,360)-180;
    a = sind((lat-lat0)/2).^2 + ...
        cosd(lat).*cosd(lat0).*sind(dlon/2).^2;
    mask = 2*6371*asin(sqrt(max(0,min(1,a))))<=radiusKm;
end

function q = qLinear(v,p)
    v = sort(v(isfinite(v)));
    assert(~isempty(v),'Cannot calculate a quantile from an empty vector.');
    z = 1+(numel(v)-1)*p;
    lo = floor(z); hi = ceil(z);
    q = v(lo)+(z-lo)*(v(hi)-v(lo));
end

function styleAxes(ax,C)
    set(ax,'FontName','Arial','FontSize',7.7,'LineWidth',0.8, ...
        'TickDir','out','Box','off','XColor',C.ink,'YColor',C.ink, ...
        'GridColor',C.grid,'GridAlpha',0.42,'Layer','top');
    grid(ax,'on');
    ax.XMinorGrid = 'off';
    ax.YMinorGrid = 'off';
end

function addTwoLineLabels(ax,ink)
    labels = {'Mackenzie-Beaufort','Kolyma-East Siberian', ...
        'Lena-Laptev','Ob-Yenisei-Kara'};
    set(ax,'XTick',1:4,'XTickLabel',{},'XLim',[0.52 4.48]);
    for si = 1:4
        parts = split(string(labels{si}),'-');
        if si==1
            labelText = sprintf('Mackenzie-\nBeaufort');
        elseif si==2
            labelText = sprintf('Kolyma-East\nSiberian');
        elseif si==3
            labelText = sprintf('Lena-\nLaptev');
        else
            labelText = sprintf('Ob-Yenisei-\nKara');
        end
        xn = (si-0.52)/(4.48-0.52);
        text(ax,xn,-0.16,labelText,'Units','normalized', ...
            'HorizontalAlignment','center','VerticalAlignment','top', ...
            'FontName','Arial','FontSize',6.9,'Color',ink, ...
            'Interpreter','none','Clipping','off');
    end
end

function panelTag(ax,label,ink)
    text(ax,0,1.035,label,'Units','normalized','Clipping','off', ...
        'FontName','Arial','FontSize',10.5,'FontWeight','bold', ...
        'Color',ink,'VerticalAlignment','bottom');
end
