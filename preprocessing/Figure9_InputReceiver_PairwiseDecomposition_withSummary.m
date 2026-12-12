%% FIGURE 9 | PAIRWISE DECOMPOSITION OF SHELF FRESHWATER CONTRASTS
% ========================================================================
% Standalone raw-data analysis: original ArcticGRO daily discharge +
% original TOPAZ4B monthly salinity. No precomputed CSV/MAT inputs.
%
% Four panels show all 61 audited May-August Q-matched year pairs.
% x = April FWV contrast (later calendar year - earlier calendar year)
% y = April-September FWV-change contrast
% colour = Timing-centroid difference (system-specific IQR units)
% dashed diagonal = zero September FWV contrast.
%
% All pairs are retained; no pair/grid cell is selected by result sign.
% FWV uses 0-50 m TOPAZ4B salinity, Sref=34.8, 450-km mouth domains,
% 5-200 m shelf, and the fixed 84-month common mask under both bottom
% closures. Primary FWC uses local-linear bottom extrapolation.
%
% Output: one 600-dpi PNG plus a command-window summary table.
% No CSV/XLSX/PDF/FIG outputs.
% MATLAB R2020b+.
%% ========================================================================
clear; clc; close all;

%% 1. PATHS AND SETTINGS
cfg = openresearch_config();
TOPAZ_DIR = cfg.topazDir;
RIVER_FILE = cfg.dailyDischargeMat;
OUT_DIR = cfg.processedOutputRoot;
previewDir = getenv('RIVER_PP_PNG_DIR');
if ~isempty(previewDir), OUT_DIR = previewDir; end
if ~isfolder(OUT_DIR), mkdir(OUT_DIR); end

assert(isfolder(TOPAZ_DIR),'TOPAZ4B directory not found: %s',TOPAZ_DIR);
assert(isfile(RIVER_FILE),'ArcticGRO daily discharge file not found: %s',RIVER_FILE);

YEARS = (2010:2023)';
NY = numel(YEARS);
MONTHS_FWV = 4:9;                   % April-September; used for fixed 84-month mask
STORE_MONTHS = [4 8 9];             % April, August, September spatial FWC fields
NS = 4;

RADIUS_KM = 450;
MIN_BATH = 5;
MAX_BATH = 200;
MAX_DEPTH = 50;
SREF = 34.8;
EXPECTED_FIXED = [489;1438;1241;2448];
EXPECTED_PAIRS = [13;9;18;21];

SYSTEMS = {'Mackenzie-Beaufort','Kolyma-East Siberian', ...
           'Lena-Laptev','Ob-Yenisei-Kara'};
SYS_DISPLAY = {'Mackenzie-Beaufort','Kolyma-East Siberian', ...
               'Lena-Laptev','Ob-Yenisei-Kara'};
MOUTH_LONS = {-136.5,160,130,[80 70]};
MOUTH_LATS = {69.5,70,72,[73 73]};
RIVER_GROUPS = {1,3,4,[5 6]}; % daily discharge columns: Mck, Yukon, Kolyma, Lena, Yenisei, Ob

COLORS = [48 107 149; 200 113 76; 100 150 135; 151 128 171]/255;
INK = [43 53 63]/255;
MUTED = [112 122 130]/255;
GRID = [218 224 228]/255;
OCEAN = [236 245 250]/255;
LAND = [246 245 241]/255;
COAST = [125 140 149]/255;

fprintf('\n============================================================\n');
fprintf('FIGURE 9 | RAW-DATA PAIRWISE FWV DECOMPOSITION\n');
fprintf('Years %d-%d | 61 fixed Q-matched pairs | raw TOPAZ4B\n',YEARS(1),YEARS(end));
fprintf('============================================================\n');

%% 2. EXACT 61 AUDITED Q-MATCHED YEAR PAIRS
% Columns are [earlier calendar year, later calendar year].
PAIR = cell(NS,1);
PAIR{1} = [ ...
    2010 2014; 2010 2016; 2010 2018; 2011 2014; 2011 2016; ...
    2011 2017; 2014 2016; 2014 2017; 2014 2018; 2016 2017; ...
    2016 2018; 2019 2023; 2021 2022];
PAIR{2} = [ ...
    2012 2015; 2012 2016; 2012 2020; 2015 2020; 2019 2021; ...
    2019 2022; 2021 2022; 2021 2023; 2022 2023];
PAIR{3} = [ ...
    2012 2014; 2012 2015; 2012 2018; 2012 2020; 2013 2015; ...
    2013 2016; 2014 2015; 2014 2018; 2014 2020; 2015 2016; ...
    2015 2018; 2015 2020; 2016 2018; 2017 2020; 2017 2022; ...
    2017 2023; 2018 2020; 2022 2023];
PAIR{4} = [ ...
    2010 2013; 2010 2016; 2010 2019; 2011 2020; 2011 2021; ...
    2013 2016; 2014 2015; 2015 2021; 2016 2019; 2016 2023; ...
    2017 2018; 2017 2019; 2017 2020; 2017 2022; 2017 2023; ...
    2018 2020; 2018 2022; 2019 2022; 2019 2023; 2020 2021; ...
    2022 2023];

assert(sum(cellfun(@(x)size(x,1),PAIR))==61,'Expected exactly 61 matched pairs.');
for s=1:NS
    assert(size(PAIR{s},1)==EXPECTED_PAIRS(s),'Unexpected pair count for %s.',SYSTEMS{s});
    assert(all(PAIR{s}(:,1)<PAIR{s}(:,2)),'Pair years must be chronological.');
    assert(all(PAIR{s}(:,2)-PAIR{s}(:,1)<=10),'Pair exceeds 10-year separation.');
    assert(all(ismember(PAIR{s}(:),YEARS)),'Pair year outside 2010-2023.');
end

%% 3. READ DAILY ARCTICGRO AND CALCULATE Q, MONTHLY FRACTIONS AND TIMING
D = load(RIVER_FILE,'date','discharge','river_names');
assert(all(isfield(D,{'date','discharge','river_names'})), ...
    'discharge.mat must contain date, discharge and river_names.');
if isdatetime(D.date)
    dateDaily = D.date(:);
else
    dateDaily = datetime(double(D.date(:)),'ConvertFrom','datenum');
end
Qdaily = double(D.discharge);
assert(size(Qdaily,1)==numel(dateDaily) && size(Qdaily,2)==6, ...
    'Expected daily discharge dimensions [records x 6 rivers].');
assert(all(~isnat(dateDaily)) && all(diff(dateDaily)>days(0)), ...
    'Daily discharge dates are invalid, duplicated or unsorted.');
expectedRivers = ["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"];
if ischar(D.river_names)
    actualRivers = lower(strip(string(cellstr(D.river_names))));
else
    actualRivers = lower(strip(string(D.river_names(:))));
end
assert(isequal(actualRivers,lower(expectedRivers)), ...
    'River order in discharge.mat differs from the audited six-river order.');

MONTHLY_Q = nan(NY,12,6);
for iy=1:NY
    yr=YEARS(iy);
    for mo=1:12
        inMonth=year(dateDaily)==yr & month(dateDaily)==mo;
        if nnz(inMonth)~=eomday(yr,mo), continue; end
        for rr=1:6
            q=Qdaily(inMonth,rr);
            if all(isfinite(q)&q>=0)
                MONTHLY_Q(iy,mo,rr)=sum(q)*86400/1e9; % km3
            end
        end
    end
end

Q_SEASONAL = nan(NY,NS);
Q_SHAPE = nan(NY,4,NS);
Q_CENTROID = nan(NY,NS);
for s=1:NS
    for iy=1:NY
        qRaw=reshape(MONTHLY_Q(iy,5:8,RIVER_GROUPS{s}),4,[]);
        if all(isfinite(qRaw(:))) && all(qRaw(:)>=0)
            qMon=sum(qRaw,2);
            qTot=sum(qMon);
            if qTot>0
                frac=qMon(:)'/qTot;
                Q_SEASONAL(iy,s)=qTot;
                Q_SHAPE(iy,:,s)=frac;
                Q_CENTROID(iy,s)=sum((1:4).*frac); % May=1 ... August=4
            end
        end
    end
end

PAIR_QDIFF = cell(NS,1);
for s=1:NS
    qdiff=nan(size(PAIR{s},1),1);
    for k=1:size(PAIR{s},1)
        i1=find(YEARS==PAIR{s}(k,1),1); i2=find(YEARS==PAIR{s}(k,2),1);
        assert(isfinite(Q_SEASONAL(i1,s))&&isfinite(Q_SEASONAL(i2,s)), ...
            'Missing May-August Q for %s pair %d-%d.',SYSTEMS{s},PAIR{s}(k,1),PAIR{s}(k,2));
        q1=Q_SEASONAL(i1,s); q2=Q_SEASONAL(i2,s);
        qdiff(k)=100*abs(q2-q1)/mean([q1 q2]);
        assert(qdiff(k)<=5.0001,'Pair %d-%d in %s fails the 5%% Q match (%.3f%%).', ...
            PAIR{s}(k,1),PAIR{s}(k,2),SYSTEMS{s},qdiff(k));
    end
    PAIR_QDIFF{s}=qdiff;
    fprintf('%-24s | %2d pairs | max Q difference %.3f%%\n', ...
        SYS_DISPLAY{s},numel(qdiff),max(qdiff));
end

%% 4. READ TOPAZ4B GRID AND PREPARE 450-km / 5-200 m SHELF DOMAINS
f0=locateTOPAZ_RAW(TOPAZ_DIR,2010,4);
lonAll=double(ncread(f0,'longitude'));
latAll=double(ncread(f0,'latitude'));
bathAll=double(ncread(f0,'model_depth'));
xx=double(ncread(f0,'x')); yy=double(ncread(f0,'y'));
zAll=double(ncread(f0,'depth')); zAll=zAll(:);
assert(isequal(size(lonAll),size(latAll),size(bathAll)), ...
    'TOPAZ longitude/latitude/bathymetry dimensions differ.');
assert(isequal(size(lonAll),[numel(xx),numel(yy)]), ...
    'TOPAZ projected grid dimensions differ from lon/lat arrays.');
nzUse=find(zAll>=MAX_DEPTH,1,'first');
assert(~isempty(nzUse)&&nzUse>=2&&abs(zAll(1))<1e-6, ...
    'TOPAZ vertical levels do not cover the upper 50 m.');
Z=zAll(1:nzUse);
dx=abs(median(diff(xx)))*100;
dy=abs(median(diff(yy)))*100;
assert(dx>0&&dy>0&&dx<100&&dy<100,'Unexpected TOPAZ projected grid spacing.');
AREA_ALL=dx*dy*((1+sind(latAll))/2).^2; % km2; same audited grid-area formula

REG=struct([]);
for s=1:NS
    dist=inf(size(lonAll));
    for im=1:numel(MOUTH_LONS{s})
        dist=min(dist,gcKm_RAW(lonAll,latAll,MOUTH_LONS{s}(im),MOUTH_LATS{s}(im)));
    end
    wetAll=isfinite(lonAll)&isfinite(latAll)&isfinite(bathAll)& ...
        bathAll>=MIN_BATH&bathAll<=MAX_BATH&dist<=RADIUS_KM;
    [ii,jj]=find(wetAll);
    assert(~isempty(ii),'No shelf cells selected for %s.',SYSTEMS{s});
    REG(s).ix=max(1,min(ii)-1):min(size(wetAll,1),max(ii)+1);
    REG(s).iy=max(1,min(jj)-1):min(size(wetAll,2),max(jj)+1);
    ix=REG(s).ix; iy=REG(s).iy;
    REG(s).wet=wetAll(ix,iy);
    REG(s).bottom=min(bathAll(ix,iy),MAX_DEPTH);
    REG(s).area=AREA_ALL(ix,iy);
    REG(s).lon=lonAll(ix,iy);
    REG(s).lat=latAll(ix,iy);
    REG(s).ids=find(REG(s).wet);
end

%% 5. READ 84 TOPAZ4B MONTHS; CALCULATE FWC AND THE FIXED COMMON MASK
% Store spatial FWC only for April, August and September, but test both
% bottom closures in every month to preserve the audited 84-month footprint.
FWV_ANNUAL=nan(NY,3,NS); % April, August, September regional FWV (km3)
FWC_MAP=cell(NS,1);       % each system: cell x year x [April, August, September]

for s=1:NS
    fprintf('\nTOPAZ4B: processing %s (%d/%d)\n',SYS_DISPLAY{s},s,NS);
    ix=REG(s).ix; iy=REG(s).iy; wet=REG(s).wet; H=REG(s).bottom; ids=REG(s).ids;
    nPix=numel(ids);
    validLinear=true(nPix,1);
    validConstant=true(nPix,1);
    STORE=nan(nPix,NY*3,'single');

    for iyYear=1:NY
        yr=YEARS(iyYear);
        for im=1:numel(MONTHS_FWV)
            mo=MONTHS_FWV(im);
            fn=locateTOPAZ_RAW(TOPAZ_DIR,yr,mo);
            so=readTOPAZcube_RAW(fn,'so',ix,iy,nzUse);
            fLinear=calcFWCLinearBottom_RAW(so,Z,H,wet,SREF);
            fConstant=calcFWCConstantBottom_RAW(so,Z,H,wet,SREF);
            validLinear=validLinear&isfinite(fLinear(ids));
            validConstant=validConstant&isfinite(fConstant(ids));

            slot=find(STORE_MONTHS==mo,1);
            if ~isempty(slot)
                STORE(:,(slot-1)*NY+iyYear)=single(fLinear(ids));
            end
        end
        fprintf('  %04d complete (%d/%d)\n',yr,iyYear,NY);
    end

    common=validLinear&validConstant;
    nFixed=nnz(common);
    if nFixed~=EXPECTED_FIXED(s)
        error(['84-month joint-mask count mismatch for %s: observed %d, expected %d. ' ...
            'Check TOPAZ files, domain and bottom-closure validity rules.'], ...
            SYSTEMS{s},nFixed,EXPECTED_FIXED(s));
    end

    areaCommon=REG(s).area(ids(common));
    lonCommon=REG(s).lon(ids(common));
    latCommon=REG(s).lat(ids(common));
    STORE=double(STORE(common,:));
    nCommon=size(STORE,1);
    FWC3=reshape(STORE,nCommon,NY,3);
    FWC_MAP{s}.lon=lonCommon(:);
    FWC_MAP{s}.lat=latCommon(:);
    FWC_MAP{s}.area=areaCommon(:);
    FWC_MAP{s}.april=squeeze(FWC3(:,:,1));
    FWC_MAP{s}.august=squeeze(FWC3(:,:,2));
    FWC_MAP{s}.september=squeeze(FWC3(:,:,3));
    FWC_MAP{s}.nFixed=nFixed;

    for iyYear=1:NY
        for im=1:3
            f=FWC3(:,iyYear,im);
            FWV_ANNUAL(iyYear,im,s)=sum(f(:).*areaCommon(:))/1000;
        end
    end
    fprintf('  Fixed common cells: %d; fixed shelf area: %.1f km2\n', ...
        nFixed,sum(areaCommon));
end

%% 6. BUILD THE 61-PAIR DECOMPOSITION FOR FIGURE 9
% Columns are system-specific percentages of mean April FWV.
PAIR_DATA=cell(NS,1);
for s=1:NS
    apr=FWV_ANNUAL(:,1,s);
    aug=FWV_ANNUAL(:,2,s);
    sep=FWV_ANNUAL(:,3,s);
    meanApril=mean(apr);
    sdApril=std(apr,0);
    timing=Q_CENTROID(:,s);
    timingIQR=percentileLinear_RAW(timing,75)-percentileLinear_RAW(timing,25);
    assert(isfinite(meanApril)&&meanApril>0&&isfinite(sdApril)&&sdApril>0&&timingIQR>0, ...
        'Invalid April FWV or Timing normalization for %s.',SYSTEMS{s});

    P=PAIR{s}; nPair=size(P,1);
    R=nan(nPair,9);
    for k=1:nPair
        y1=P(k,1); y2=P(k,2);
        i1=find(YEARS==y1,1); i2=find(YEARS==y2,1);
        dApr=apr(i2)-apr(i1);
        dSeason=(sep(i2)-apr(i2))-(sep(i1)-apr(i1));
        dSep=sep(i2)-sep(i1);
        residual=dSep-(dApr+dSeason);
        assert(abs(residual)<1e-7,'FWV decomposition identity failed for %s %d-%d.', ...
            SYSTEMS{s},y1,y2);
        dTiming=(timing(i2)-timing(i1))/timingIQR;
        meanStateZ=(mean([apr(i1),apr(i2)])-meanApril)/sdApril;
        R(k,:)=[y1 y2 100*dApr/meanApril 100*dSeason/meanApril ...
            100*dSep/meanApril dTiming meanStateZ PAIR_QDIFF{s}(k) residual];
    end
    PAIR_DATA{s}=R;
end

%% 6B. PRINT INPUT- AND RECEIVER-SIDE FWV COMPONENT SUMMARY
% Focus on Kolyma (timing-related comparison) and Lena (antecedent-FWV
% comparison). All three FWV contrasts are already normalized by each
% system's mean April FWV in PAIR_DATA columns 3-5.
% Component shares are descriptive shares of absolute component magnitude,
% NOT causal contributions to September FWV. The cancellation index is 0
% when the two components reinforce one another and increases when they
% oppose and partly cancel one another.
SUMMARY_SYSTEMS = [2 3];  % Kolyma-East Siberian; Lena-Laptev
SUMMARY = struct([]);
for jj = 1:numel(SUMMARY_SYSTEMS)
    s = SUMMARY_SYSTEMS(jj);
    P = PAIR_DATA{s};
    dApr = P(:,3);
    dSeason = P(:,4);
    dSep = P(:,5);

    componentMagnitude = abs(dApr) + abs(dSeason);
    valid = isfinite(dApr) & isfinite(dSeason) & isfinite(dSep) & ...
        componentMagnitude > 1e-8;

    anteShare = 100*abs(dApr(valid))./componentMagnitude(valid);
    seasonShare = 100*abs(dSeason(valid))./componentMagnitude(valid);
    cancellation = 100*(1-abs(dSep(valid))./componentMagnitude(valid));
    cancellation = max(0,min(100,cancellation)); % numerical safeguard
    opposite = (dApr(valid).*dSeason(valid)) < 0;

    SUMMARY(jj).System = SYSTEMS{s};
    SUMMARY(jj).N = nnz(valid);
    SUMMARY(jj).AbsApril = abs(dApr(valid));
    SUMMARY(jj).AbsSeason = abs(dSeason(valid));
    SUMMARY(jj).AbsSeptember = abs(dSep(valid));
    SUMMARY(jj).AnteShare = anteShare;
    SUMMARY(jj).SeasonShare = seasonShare;
    SUMMARY(jj).Cancellation = cancellation;
    SUMMARY(jj).OppositeN = nnz(opposite);
    SUMMARY(jj).OppositePct = 100*mean(opposite);
end

fprintf('\n============================================================\n');
fprintf('PAIRWISE FWV COMPONENT SUMMARY: KOLYMA AND LENA\n');
fprintf('All FWV differences are normalized by the system-specific mean April FWV.\n');
fprintf('Values are median [25th, 75th percentiles] across matched pairs.\n');
fprintf('Component shares are absolute-magnitude shares, not causal contributions.\n');
fprintf('============================================================\n');
fprintf('%-48s | %-24s | %-24s\n', ...
    'Metric','Kolyma-East Siberian','Lena-Laptev');
fprintf('%s\n',repmat('-',1,103));

metricLabels = { ...
    'Absolute April FWV contrast (%)', ...
    'Absolute Apr-Sep FWV-change contrast (%)', ...
    'Absolute September FWV contrast (%)', ...
    'Antecedent magnitude share (%)', ...
    'Seasonal-change magnitude share (%)', ...
    'Cancellation index (%)'};
metricFields = {'AbsApril','AbsSeason','AbsSeptember', ...
    'AnteShare','SeasonShare','Cancellation'};
for im = 1:numel(metricLabels)
    v1 = SUMMARY(1).(metricFields{im});
    v2 = SUMMARY(2).(metricFields{im});
    fprintf('%-48s | %-24s | %-24s\n',metricLabels{im}, ...
        medianIQRText_RAW(v1),medianIQRText_RAW(v2));
end
fprintf('%-48s | %-24s | %-24s\n','Opposite-sign component pairs (%)', ...
    sprintf('%.1f%% (%d/%d)',SUMMARY(1).OppositePct, ...
        SUMMARY(1).OppositeN,SUMMARY(1).N), ...
    sprintf('%.1f%% (%d/%d)',SUMMARY(2).OppositePct, ...
        SUMMARY(2).OppositeN,SUMMARY(2).N));
fprintf('%s\n',repmat('-',1,103));
fprintf('N = %d Kolyma pairs; %d Lena pairs.\n',SUMMARY(1).N,SUMMARY(2).N);
fprintf('============================================================\n\n');

%% 7. FIGURE 9 | PAIRWISE DECOMPOSITION OF SHELF FWV CONTRASTS
% Fit the 2-by-2 grid to a typical Word manuscript text width.
canvas = [16.5 17.0];
fig9 = figure('Color','w','Renderer','painters','Units','centimeters', ...
    'WindowStyle','normal','Position',[1 1 canvas],'InvertHardcopy','off');
panelSizeCm = 6.35;
panelWidth = panelSizeCm/canvas(1);
panelHeight = panelSizeCm/canvas(2);
panelPos = [.123 .559 panelWidth panelHeight; .550 .559 panelWidth panelHeight; ...
            .123 .142 panelWidth panelHeight; .550 .142 panelWidth panelHeight];

allPairs = vertcat(PAIR_DATA{:});
xyLim = max(5,5*ceil(1.08*max(abs(allPairs(:,3:4)),[],'all')/5));
timingLim = max(1,ceil(max(abs(allPairs(:,6)))*2)/2);
tickStep = max(5,5*round(xyLim/10));
ticks = (-floor(xyLim/tickStep):floor(xyLim/tickStep))*tickStep;
cmap = blueWhiteOrange_RAW(257);
zeroSeptemberColor = [.28 .32 .36];
ax = gobjects(NS,1);

for s = 1:NS
    ax(s) = axes('Parent',fig9,'Units','normalized','Position',panelPos(s,:));
    hold(ax(s),'on');
    pairs = PAIR_DATA{s};

    xline(ax(s),0,':','Color',[.51 .55 .59],'LineWidth',.85);
    yline(ax(s),0,':','Color',[.51 .55 .59],'LineWidth',.85);
    plot(ax(s),[-xyLim xyLim],[xyLim -xyLim],'--', ...
        'Color',zeroSeptemberColor,'LineWidth',1.10);
    scatter(ax(s),pairs(:,3),pairs(:,4),47,pairs(:,6),'o','filled', ...
        'MarkerEdgeColor',INK,'LineWidth',.90);

    set(ax(s),'XLim',[-xyLim xyLim],'YLim',[-xyLim xyLim], ...
        'XTick',ticks,'YTick',ticks,'FontName','Arial','FontSize',10.1, ...
        'LineWidth',.85, ...
        'TickDir','out','Box','off','XColor',INK,'YColor',INK, ...
        'GridColor',GRID,'GridAlpha',.17,'Layer','bottom');
    grid(ax(s),'on');
    colormap(ax(s),cmap);
    caxis(ax(s),[-timingLim timingLim]);
    axis(ax(s),'square');
    title(ax(s),sprintf(SYS_DISPLAY{s}), ...
        'FontName','Arial','FontSize',10.8,'FontWeight','bold','Color',INK);
    if s<=2, ax(s).XTickLabel = {}; end
    if mod(s,2)==0, ax(s).YTickLabel = {}; end
end

labelAx = axes('Parent',fig9,'Position',[0 0 1 1], ...
    'Visible','off','XLim',[0 1],'YLim',[0 1]);
gridCentre = (panelPos(1,1)+panelPos(2,1)+panelWidth)/2;
gridMidY = (panelPos(3,2)+panelPos(1,2)+panelHeight)/2;
text(labelAx,gridCentre,.091,'April freshwater volume difference (% of April mean)', ...
    'HorizontalAlignment','center','FontName','Arial','FontSize',10.3,'Color',INK);
text(labelAx,.026,gridMidY, ...
    'Apr–Sep freshwater volume change difference (% of April mean)', ...
    'Rotation',90,'HorizontalAlignment','center','FontName','Arial','FontSize',10.3, ...
    'Color',INK);

% The shared bar sits below the grid so the panels can use the page width.
barWidth = .415;
cb = colorbar(ax(3),'southoutside');
cb.Units = 'normalized';
cb.Position = [gridCentre-barWidth/2 .052 barWidth .014];
ax(3).Position = panelPos(3,:);
cb.Ticks = [-timingLim 0 timingLim];
cb.FontName = 'Arial';
cb.FontSize = 9.4;
cb.Box = 'off';
cb.Label.String = 'Timing difference (IQR)';
cb.Label.FontSize = 9.7;

out9 = fullfile(OUT_DIR,'Figure9_InputReceiver_PairwiseDecomposition.png');
drawnow;
exportOptions = {'Resolution',600,'BackgroundColor','white'};
if ~verLessThan('matlab','25.1')
    exportOptions = [exportOptions, {'Padding',50}];
end
exportgraphics(fig9,out9,exportOptions{:});

figureDataDir = fullfile(cfg.processedOutputRoot,'Figure9');
if ~isfolder(figureDataDir), mkdir(figureDataDir); end
savefig(fig9,fullfile(figureDataDir,'Figure9.fig'));


fprintf('\nFigure 9 saved: %s\n',out9);


fprintf('\nFigure 9 raw-data calculation and plotting complete.\n');

%% ========================================================================
% LOCAL FUNCTIONS
%% ========================================================================
function out = medianIQRText_RAW(x)
    x = double(x(:));
    x = x(isfinite(x));
    if isempty(x)
        out = 'NA';
        return;
    end
    q25 = percentileLinear_RAW(x,25);
    q75 = percentileLinear_RAW(x,75);
    out = sprintf('%.1f [%.1f, %.1f]',median(x),q25,q75);
end

function fn=locateTOPAZ_RAW(folder,yr,mo)
    pat=sprintf('*_%04d%02d15_*.nc',yr,mo);
    ff=dir(fullfile(folder,sprintf('%04d',yr),pat));
    assert(numel(ff)==1,'Missing/duplicate TOPAZ4B %04d-%02d file.',yr,mo);
    fn=fullfile(ff(1).folder,ff(1).name);
    t=double(ncread(fn,'time'));
    d=datetime(1950,1,1)+hours(t(1));
    assert(year(d)==yr&&month(d)==mo,'TOPAZ4B time mismatch: %s',fn);
end

function d=gcKm_RAW(lon,lat,lon0,lat0)
    dl=mod(lon-lon0+180,360)-180;
    h=sind((lat-lat0)/2).^2+cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    d=2*6371*asin(sqrt(max(0,min(1,h))));
end

function S=readTOPAZcube_RAW(fn,name,ix,iy,nz)
    S=double(ncread(fn,name,[ix(1) iy(1) 1 1],[numel(ix),numel(iy),nz,1]));
    S=reshape(S,numel(ix),numel(iy),nz);
    S(~isfinite(S)|abs(S)>1e10)=NaN;
end

function FWC=calcFWCConstantBottom_RAW(S,Z,H,wet,Sref)
    [nx,ny,nz]=size(S); FWC=zeros(nx,ny);
    valid=isfinite(S)&S>=0&S<=45;
    bad=wet&~valid(:,:,1);
    for iz=1:nz-1
        dz=max(0,min(H,Z(iz+1))-Z(iz));
        active=wet&dz>1e-8;
        full=active&H>=Z(iz+1)-1e-8;
        part=active&~full;
        a=S(:,:,iz); b=S(:,:,iz+1);
        va=valid(:,:,iz); vb=valid(:,:,iz+1);
        bad=bad|(full&~(va&vb))|(part&~va);
        good=full&va&vb;
        FWC(good)=FWC(good)+(1-(a(good)+b(good))/(2*Sref)).*dz(good);
        good=part&va;
        FWC(good)=FWC(good)+(1-a(good)/Sref).*dz(good);
    end
    FWC(~(wet&~bad&H>0))=NaN;
end

function FWC=calcFWCLinearBottom_RAW(S,Z,H,wet,Sref)
    [nx,ny,nz]=size(S); FWC=zeros(nx,ny);
    valid=isfinite(S)&S>=0&S<=45;
    bad=wet&~valid(:,:,1);
    for iz=1:nz-1
        full=wet&H>=Z(iz+1)-1e-8;
        bad=bad|(full&~(valid(:,:,iz)&valid(:,:,iz+1)));
        good=full&valid(:,:,iz)&valid(:,:,iz+1);
        a=S(:,:,iz); b=S(:,:,iz+1);
        FWC(good)=FWC(good)+(1-(a(good)+b(good))/(2*Sref))*(Z(iz+1)-Z(iz));
    end
    tailMissing=false(nx,ny); tailOut=false(nx,ny);
    for iz=2:nz-1
        tail=wet&H>Z(iz)+1e-8&H<Z(iz+1)-1e-8;
        have=valid(:,:,iz-1)&valid(:,:,iz);
        tailMissing=tailMissing|(tail&~have);
        delta=H-Z(iz);
        prev=S(:,:,iz-1); top=S(:,:,iz);
        gradient=(top-prev)/(Z(iz)-Z(iz-1));
        sBottom=top+gradient.*delta;
        physical=isfinite(sBottom)&sBottom>=0&sBottom<=45;
        tailOut=tailOut|(tail&have&~physical);
        good=tail&have&physical;
        fTop=1-top/Sref; fBottom=1-sBottom/Sref;
        FWC(good)=FWC(good)+.5*(fTop(good)+fBottom(good)).*delta(good);
    end
    bad=bad|tailMissing|tailOut;
    FWC(~(wet&~bad&H>0))=NaN;
end

function ok=geoRadius_RAW(lon,lat,lon0,lat0,radiusKm)
    dl=mod(lon-lon0+180,360)-180;
    h=sind((lat-lat0)/2).^2+cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    ok=2*6371*asin(sqrt(max(0,min(1,h))))<=radiusKm;
end

function q=percentileLinear_RAW(x,p)
    x=sort(double(x(isfinite(x))));
    if isempty(x), q=NaN; return; end
    p=max(0,min(100,double(p)))/100;
    h=1+(numel(x)-1)*p; lo=floor(h); hi=ceil(h);
    if lo==hi, q=x(lo); else, q=x(lo)+(h-lo)*(x(hi)-x(lo)); end
end

function cm=blueWhiteOrange_RAW(n)
    % Increase contrast around zero while retaining the full timing range.
    colors = [31 94 139; 119 168 198; 248 248 244; 221 153 113; 171 71 37]/255;
    cm = interp1([0 .33 .5 .67 1],colors,linspace(0,1,n)','linear');
end

function [lonRing,latRing]=geodesicRing_RAW(lon0,lat0,radiusKm)
    theta=linspace(0,2*pi,361); delta=radiusKm/6371;
    lat0r=deg2rad(lat0); lon0r=deg2rad(lon0);
    lat=asin(sin(lat0r)*cos(delta)+cos(lat0r)*sin(delta).*cos(theta));
    lon=lon0r+atan2(sin(theta).*sin(delta).*cos(lat0r), ...
        cos(delta)-sin(lat0r).*sin(lat));
    lonRing=mod(rad2deg(lon)+180,360)-180;
    latRing=rad2deg(lat);
end

function [lonSq,latSq]=squareMercatorBounds_RAW(lonLim,latLim)
    x=deg2rad(lonLim(:));
    y=log(tan(pi/4+deg2rad(latLim(:))/2));
    xc=mean(x); yc=mean(y);
    span=1.06*max(diff(x),diff(y));
    xs=xc+[-.5 .5]*span;
    ys=yc+[-.5 .5]*span;
    lonSq=rad2deg(xs);
    latSq=rad2deg(2*atan(exp(ys))-pi/2);
    latSq(1)=max(50,latSq(1)); latSq(2)=min(84,latSq(2));
end

function drawPairMap_RAW(ax,lon,lat,val,panelTitle,lonLim,latLim, ...
    mouthLon,mouthLat,radiusKm,cLim,cMap,ocean,land,coast,ink,gridColor)
    axes(ax); %#ok<LAXES>
    hold(ax,'on');
    set(ax,'Color',ocean,'FontName','Arial','FontSize',7.0, ...
        'LineWidth',.65,'XColor',ink,'YColor',ink,'Layer','top');
    try
        set(ax,'PositionConstraint','innerposition');
    catch
        set(ax,'ActivePositionProperty','position');
    end
    panelPosition=get(ax,'Position');
    [lonSq,latSq]=squareMercatorBounds_RAW(lonLim,latLim);
    m_proj('mercator','lon',lonSq,'lat',latSq);
    xt=ceil(lonSq(1)/5)*5:5:floor(lonSq(2)/5)*5;
    yt=ceil(latSq(1)/2)*2:2:floor(latSq(2)/2)*2;
    if numel(xt)<2, xt=linspace(lonSq(1),lonSq(2),3); end
    if numel(yt)<2, yt=linspace(latSq(1),latSq(2),3); end
    m_grid('box','on','xtick',xt,'ytick',yt,'tickstyle','dd', ...
        'xaxisloc','bottom','yaxisloc','left','fontsize',6.8, ...
        'fontname','Arial','backgroundcolor',ocean, ...
        'color',gridColor,'linewidth',.45,'tickdir','out');
    m_coast('patch',land,'edgecolor',coast,'linewidth',.55);
    good=isfinite(lon)&isfinite(lat)&isfinite(val);
    if any(good)
        [xp,yp]=m_ll2xy(lon(good),lat(good));
        scatter(ax,xp,yp,12,val(good),'s','filled', ...
            'MarkerEdgeColor','none');
    end
    colormap(ax,cMap); caxis(ax,[-cLim cLim]);
    [ringLon,ringLat]=geodesicRing_RAW(mouthLon,mouthLat,radiusKm);
    m_line(ringLon,ringLat,'LineStyle','--','Color',[.27 .38 .48],'LineWidth',.9);
    m_plot(mouthLon,mouthLat,'^','MarkerSize',5.4, ...
        'MarkerFaceColor',[.76 .29 .22],'MarkerEdgeColor','w','LineWidth',.5);
    m_coast('line','Color',coast,'LineWidth',.55);
    title(ax,panelTitle,'FontName','Arial','FontSize',8.3, ...
        'FontWeight','bold','Color',ink,'Interpreter','none');
    set(ax,'Box','on','LineWidth',.65,'Units','normalized','Position',panelPosition);
end
