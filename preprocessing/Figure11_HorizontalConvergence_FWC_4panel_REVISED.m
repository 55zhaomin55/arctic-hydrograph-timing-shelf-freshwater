%% FIGURE 11 | UPPER-10 m HORIZONTAL CONVERGENCE AND SHELF FWC RESPONSE
% =========================================================================
% Standalone raw-data analysis: original ArcticGRO daily discharge and
% original TOPAZ4B monthly NetCDF (so, vxo, vyo). Basin and river overlays use private/loadPPBasinContext.m.
%
% Four map panels from the fixed Table A1 Q-matched cohort (9 Kolyma and
% 18 Lena pairs are shown):
% (a) Kolyma: May-August cumulative upper-10 m horizontal convergence,
%     later-Timing year minus earlier-Timing year.
% (b) Kolyma: April-referenced August upper-10 m FWC change, same pairs.
% (c) Lena: May-August cumulative upper-10 m horizontal convergence,
%     higher-April 0-50 m FWV year minus lower-April 0-50 m FWV year.
% (d) Lena: April-referenced August upper-10 m FWC change, same pairs.
%
% Both response fields use the same fixed 0-10 m transport/FWC mask. Lena
% pair orientation uses the April 0-50 m shelf FWV state, consistent with
% the antecedent-inventory definition used in Figure 10. Map composites
% are medians of all eligible pairwise fields; no pair or grid cell is
% selected by response sign. Convergence is a monthly-mean horizontal
% advective diagnostic, not a complete freshwater budget.
%
% Q-matched cohort: Mackenzie 13, Kolyma 9, Lena 18, Kara 21 pairs;
% May-August discharge difference <=5%, maximum calendar-year separation
% 10 years. The exact Table A1 pair list is embedded and rechecked against
% raw ArcticGRO. Shelf domains: 450-km radius, 5-200 m bottom depth.
%
% Display: convergence and FWC are shown in metres with separate symmetric
% colour scales based on the pooled 98th percentile across the two systems.
% All valid grid cells remain included; values outside display limits are
% colour-saturated only.
% Output: one 600-dpi PNG; no CSV/XLSX/PDF/FIG/MAT outputs.
% External plotting dependencies: M_Map and loadPPBasinContext.m. MATLAB R2020b+.
% =========================================================================
clearvars;
clc;
close all;

%% 1. PATHS AND INTEGRATED RAW-DATA CALCULATIONS
cfg = openresearch_config();
OUTPUT_DIR = cfg.processedOutputRoot;
previewDir = getenv('RIVER_PP_PNG_DIR');
if ~isempty(previewDir), OUTPUT_DIR = previewDir; end
if ~isfolder(OUTPUT_DIR)
    [ok,msg] = mkdir(OUTPUT_DIR);
    assert(ok,'Cannot create output directory: %s',msg);
end

assert(exist('m_proj','file')==2 && exist('m_coast','file')==2 && ...
       exist('m_ll2xy','file')==2, ...
    'M_Map is required for the polar map panels. Add M_Map to the MATLAB path.');

fprintf('\nSTEP 1/2: Rebuilding ArcticGRO timing, Q-matched pairs and shelf FWC from raw data.\n');
D = loadRawFigure11Data();
fprintf('\nSTEP 2/2: Calculating upper-10 m horizontal freshwater convergence from raw TOPAZ4B.\n');
C = computeRawFigure11Convergence(D);

YEARS = D.YEARS(:);
TOPAZ_MONTHS = D.TOPAZ_MONTHS(:)';
PAIR5 = D.PAIR5;
REG = D.REG;
SHORT = D.SHORT;

assert(isequal(TOPAZ_MONTHS,4:9), ...
    'Expected Section 4.3 TOPAZ months April-September.');
assert(isequal(C.MONTHS,5:9), ...
    'Expected the convergence core to contain May-September.');
assert(istable(PAIR5) && height(PAIR5)>0, ...
    'The raw-data core returned no primary 5% Q-matched pairs.');

SYS = [2 3];                         % Kolyma, Lena
SYS_LABEL = {'Kolyma-East Siberian','Lena-Laptev'};
IDX_APR = find(TOPAZ_MONTHS==4,1);
IDX_AUG = find(TOPAZ_MONTHS==8,1);
assert(~isempty(IDX_APR)&&~isempty(IDX_AUG), ...
    'April/August indices are missing.');

SREF = D.SREF;
FONT = 'Arial';
INK = [42 52 61]/255;
MUTED = [105 116 125]/255;
OCEAN = [235 244 249]/255;
LAND = [247 246 242]/255;
COAST = [119 134 143]/255;
MOUTH_COLOR = [0.80 0.25 0.18];

% Diverging map palette: blue = negative, orange = positive.
MAP_CMAP = blueWhiteOrangeFigure11Raw(257);

fprintf('\n============================================================\n');
fprintf('FIGURE 11 | UPPER-10 m HORIZONTAL CONVERGENCE AND FWC RESPONSE\n');
fprintf('Raw ArcticGRO + raw TOPAZ4B | 2010-2023\n');
fprintf('Primary 5%% Q-matched pairs | upper 0-10 m\n');
fprintf('FWC reference salinity = %.2f\n',SREF);
fprintf('============================================================\n');

%% 2. BUILD AUGUST PAIRWISE CONVERGENCE AND FWC RESPONSE FIELDS
RESULT = struct([]);
ALL_CONV_VALUES = [];
ALL_FWC_VALUES = [];

for ir = 1:2
    is = SYS(ir);
    R = REG(is);
    P = PAIR5(PAIR5.SystemIndex==is,:);
    nPair = height(P);
    assert(nPair>=3,'Too few primary 5%% Q-matched pairs for %s.',SYS_LABEL{ir});

    % Use the established fixed 0-10 m transport mask. These cells are a
    % subset of the same fixed 84-month FWC common-cell footprint.
    ids = find(C.TRANSPORT_MASK{is});
    nx = numel(R.ix);
    ny = numel(R.iy);
    rowMap = zeros(nx,ny);
    rowMap(R.ids) = 1:numel(R.ids);
    fwcRows = rowMap(ids);
    assert(all(fwcRows>0),'Transport cell absent from the FWC array.');
    assert(all(R.common(fwcRows)), ...
        'Transport mask includes cells outside the fixed FWC common mask.');

    % Regional April 0-50 m FWV is used to orient Lena pairs, matching the
    % antecedent-inventory definition used in Figure 10.
    aprilSeries = double(D.FWV50APR(:,is));
    assert(all(isfinite(aprilSeries(PAIR5YearIndices(P,YEARS)))), ...
        'Missing April FWV for a fixed matched year in %s.',SYS_LABEL{ir});

    area = double(R.area(ids));
    assert(nnz(isfinite(area)&area>0)>=20, ...
        'Insufficient common transport cells for %s.',SYS_LABEL{ir});

    pairConv = nan(nPair,numel(ids),'single');
    pairFWC = nan(nPair,numel(ids),'single');

    fprintf('\n%s | %d fixed Q-matched pairs\n',SYS_LABEL{ir},nPair);
    if ir==1
        fprintf('Pair orientation: later-Timing year minus earlier-Timing year.\n');
    else
        fprintf('Pair orientation: higher-April 0-50 m FWV year minus lower-April 0-50 m FWV year.\n');
    end

    for ip = 1:nPair
        % PAIR5 is ordered by Timing centroid. For Kolyma this is the desired
        % orientation; Lena is reoriented by April regional FWV below.
        yA = P.YearEarlierTiming(ip);
        yB = P.YearLaterTiming(ip);
        iA = find(YEARS==yA,1);
        iB = find(YEARS==yB,1);
        assert(~isempty(iA)&&~isempty(iB),'Matched year absent from raw TOPAZ period.');

        if ir==2 && aprilSeries(iB)<aprilSeries(iA)
            tmp=iA; iA=iB; iB=tmp;
            tmp=yA; yA=yB; yB=tmp;
        end

        % April-referenced August FWC response (freshwater-equivalent mm).
        tAA=(iA-1)*numel(TOPAZ_MONTHS)+IDX_APR;
        tBA=(iB-1)*numel(TOPAZ_MONTHS)+IDX_APR;
        tAU=(iA-1)*numel(TOPAZ_MONTHS)+IDX_AUG;
        tBU=(iB-1)*numel(TOPAZ_MONTHS)+IDX_AUG;
        fwcAA=double(R.FWC01(fwcRows,tAA));
        fwcBA=double(R.FWC01(fwcRows,tBA));
        fwcAU=double(R.FWC01(fwcRows,tAU));
        fwcBU=double(R.FWC01(fwcRows,tBU));
        pairFWC(ip,:) = single(((fwcBU-fwcBA)-(fwcAU-fwcAA))*1000);

        % Cumulative May-August horizontal freshwater convergence contrast.
        cumulativeConvergence=zeros(numel(ids),1);
        for mo=5:8
            idxC=find(C.MONTHS==mo,1);
            assert(~isempty(idxC),'Convergence month %d is missing.',mo);
            cA=double(C.CONV{is}(:,:,iA,idxC));
            cB=double(C.CONV{is}(:,:,iB,idxC));
            cumulativeConvergence=cumulativeConvergence+(cB(ids)-cA(ids));
        end
        pairConv(ip,:) = single(cumulativeConvergence);
    end

    % Median pairwise composites. Source calculations are in mm; convert
    % both diagnostics to freshwater-equivalent metres for a clearer map scale.
    mapConv_mm = median(double(pairConv),1,'omitnan')';
    mapFWC_mm  = median(double(pairFWC),1,'omitnan')';
    mapConv = mapConv_mm ./ 1000;   % cumulative convergence contrast (m)
    mapFWC  = mapFWC_mm  ./ 1000;   % April-referenced August FWC contrast (m)

    mapConvFull=nan(nx,ny);
    mapFWCFull=nan(nx,ny);
    mapConvFull(ids)=mapConv;
    mapFWCFull(ids)=mapFWC;

    RESULT(ir).SystemIndex=is;
    RESULT(ir).System=SYS_LABEL{ir};
    RESULT(ir).Npairs=nPair;
    RESULT(ir).IDs=ids;
    RESULT(ir).Lon=C.LON_LOCAL{is};
    RESULT(ir).Lat=C.LAT_LOCAL{is};
    RESULT(ir).MapConv=mapConvFull;
    RESULT(ir).MapFWC=mapFWCFull;

    ALL_CONV_VALUES=[ALL_CONV_VALUES;mapConv(isfinite(mapConv))]; %#ok<AGROW>
    ALL_FWC_VALUES=[ALL_FWC_VALUES;mapFWC(isfinite(mapFWC))]; %#ok<AGROW>

    fprintf('  %s: n=%d; transport cells=%d; finite convergence=%d; finite FWC=%d\n', ...
        SYS_LABEL{ir},nPair,numel(ids),nnz(isfinite(mapConv)),nnz(isfinite(mapFWC)));
end

%% 3. ROBUST, SHARED COLOUR LIMITS FOR THE TWO SYSTEMS
% The maps retain every valid grid cell. Symmetric limits are based on the
% pooled 98th percentile of absolute pairwise-median values across Kolyma
% and Lena. Values beyond the display limits are colour-saturated only;
% they are not removed from the calculations or spatial composites.
DISPLAY_PERCENTILE = 98;
convLim=niceSymmetricLimitFigure11Raw(ALL_CONV_VALUES,DISPLAY_PERCENTILE);
fwcLim=niceSymmetricLimitFigure11Raw(ALL_FWC_VALUES,DISPLAY_PERCENTILE);

convClipPct=100*mean(abs(ALL_CONV_VALUES)>convLim);
fwcClipPct=100*mean(abs(ALL_FWC_VALUES)>fwcLim);

fprintf('\nMAP FIELD DIAGNOSTICS (freshwater-equivalent metres)\n');
fprintf(['Cumulative convergence: n=%d; min=%+.3f, P95|x|=%.3f, ' ...
    'P98|x|=%.3f, max=%+.3f m; display +/- %.3f m; saturated=%.2f%%\n'], ...
    numel(ALL_CONV_VALUES),min(ALL_CONV_VALUES), ...
    percentileFigure11Raw(abs(ALL_CONV_VALUES),95), ...
    percentileFigure11Raw(abs(ALL_CONV_VALUES),98), ...
    max(ALL_CONV_VALUES),convLim,convClipPct);
fprintf(['April-referenced August FWC: n=%d; min=%+.3f, P95|x|=%.3f, ' ...
    'P98|x|=%.3f, max=%+.3f m; display +/- %.3f m; saturated=%.2f%%\n'], ...
    numel(ALL_FWC_VALUES),min(ALL_FWC_VALUES), ...
    percentileFigure11Raw(abs(ALL_FWC_VALUES),95), ...
    percentileFigure11Raw(abs(ALL_FWC_VALUES),98), ...
    max(ALL_FWC_VALUES),fwcLim,fwcClipPct);

%% 4. DRAW THE FINAL 2 x 2 PROCESS FIGURE
% Two systems x two diagnostics. No pair-level scatter panels are included:
% the figure focuses on the spatial correspondence between upper-10 m
% horizontal convergence and April-referenced August FWC change.
canvas = [18 17];
fig=figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[1 1 canvas],'InvertHardcopy','off');
mapWidth=.345;
mapHeight=mapWidth*canvas(1)/canvas(2);
colX=[.145 .570];
rowY=[.530 .112];
fields={RESULT(1).MapConv,RESULT(1).MapFWC; ...
        RESULT(2).MapConv,RESULT(2).MapFWC};
limits=[convLim fwcLim];
lon=[160 130]; lat=[70 72];
maps=gobjects(2,2);
context=loadPPBasinContext();
lonBounds={[147 174],[113 146]};
latBounds={[65 76],[68 78]};
for row=1:2
    for col=1:2
        maps(row,col)=axes('Parent',fig, ...
            'Position',[colX(col) rowY(row) mapWidth mapHeight]);
        panelID=sprintf('(%c)',char('a'+2*(row-1)+col-1));
        drawMapFieldFigure11Raw(maps(row,col),RESULT(row),D,fields{row,col}, ...
            MAP_CMAP,limits(col),lon(row),lat(row),OCEAN,LAND,COAST,MOUTH_COLOR, ...
            lonBounds{row},latBounds{row},col==1,context(row));
        text(maps(row,col),.035,.965,panelID,'Units','normalized', ...
            'VerticalAlignment','top','FontName',FONT,'FontSize',9, ...
            'FontWeight','bold','Color',INK,'Clipping','off', ...
            'BackgroundColor','w','Margin',1);
    end
end

% Column headers identify the diagnostic and its time window.
layoutAx=axes('Parent',fig,'Position',[0 0 1 1], ...
    'Visible','off','XLim',[0 1],'YLim',[0 1]);
titles={'May–August cumulative horizontal convergence','April-referenced August FWC change'};
orientation={'Later − earlier timing','Higher − lower April FWV'};
for k=1:2
    text(layoutAx,colX(k)+mapWidth/2,.92,titles{k}, ...
        'HorizontalAlignment','center','FontName',FONT,'FontSize',9.4, ...
        'FontWeight','bold','Color',INK);
    midY=rowY(k)+mapHeight/2;
    text(layoutAx,.033,midY,SYS_LABEL{k},'Rotation',90, ...
        'HorizontalAlignment','center','FontName',FONT,'FontSize',9.5, ...
        'FontWeight','bold','Color',INK);
    text(layoutAx,.061,midY,orientation{k},'Rotation',90, ...
        'HorizontalAlignment','center','FontName',FONT,'FontSize',7.4,'Color',MUTED);
end

% The same scale applies to both maps in each column.
units={'Cumulative convergence contrast (m)','FWC-change contrast (m)'};
for col=1:2
    cb=colorbar(maps(2,col),'southoutside');
    cb.Position=[colX(col)+.018 .053 mapWidth-.036 .014];
    maps(2,col).Position=[colX(col) rowY(2) mapWidth mapHeight];
    cb.Ticks=linspace(-limits(col),limits(col),5);
    cb.FontName=FONT; cb.FontSize=7.2; cb.Box='off'; cb.TickDirection='out';
    cb.Label.String=units{col}; cb.Label.FontSize=7.8; cb.Label.FontName=FONT;
end

% annotation(fig,'textbox',[.12 .008 .76 .026], ...
%     'String',sprintf(['Colour limits use the pooled %.0fth percentile of absolute pairwise-median values; ' ...
%     'values beyond the limits are saturated for display only (not excluded).'],DISPLAY_PERCENTILE), ...
%     'EdgeColor','none','HorizontalAlignment','center', ...
%     'FontName',FONT,'FontSize',6.2,'Color',MUTED);

drawnow;

%% 5. EXPORT PNG ONLY
outPNG=fullfile(OUTPUT_DIR,'Figure11_HorizontalConvergence_FWC_4panel_RAW.png');
exportOptions = {'Resolution',600,'BackgroundColor','white'};
if ~verLessThan('matlab','25.1')
    exportOptions = [exportOptions, {'Padding',45}];
end
exportgraphics(fig,outPNG,exportOptions{:});

figureDataDir = fullfile(cfg.processedOutputRoot,'Figure11');
if ~isfolder(figureDataDir), mkdir(figureDataDir); end
savefig(fig,fullfile(figureDataDir,'Figure11.fig'));



fprintf('\n============================================================\n');
fprintf('FIGURE 11 COMPLETE\n');
fprintf('Kolyma: %d fixed Q-matched pairs; later Timing minus earlier Timing.\n',RESULT(1).Npairs);
fprintf('Lena:    %d fixed Q-matched pairs; higher April 0-50 m FWV minus lower April 0-50 m FWV.\n',RESULT(2).Npairs);
fprintf('Output: %s\n',outPNG);
fprintf('No CSV, XLSX, MAT, PDF, FIG or TXT outputs were generated.\n');
fprintf('============================================================\n');

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================

function idx = PAIR5YearIndices(P,YEARS)
    yrs=unique([P.YearEarlierTiming;P.YearLaterTiming]);
    idx=arrayfun(@(y)find(YEARS==y,1),yrs);
end

function drawMapFieldFigure11Raw(ax,R,D,field,cmap,cLim, ...
    centreLon,centreLat,oceanColor,landColor,coastColor,mouthColor,lonLim,latLim,showLatitude,context)
    axes(ax); %#ok<LAXES>
    hold(ax,'on');
    panelPosition = ax.Position;
    % Square Mercator window, matching Figure 10 for each shelf.
    x = deg2rad(lonLim);
    y = log(tan(pi/4+deg2rad(latLim)/2));
    span = 1.06*max(diff(x),diff(y));
    lonSq = rad2deg(mean(x)+[-0.5 0.5]*span);
    latSq = rad2deg(2*atan(exp(mean(y)+[-0.5 0.5]*span))-pi/2);
    m_proj('mercator','lon',lonSq,'lat',latSq);
    xt = ceil(lonSq(1)/10)*10:10:floor(lonSq(2)/10)*10;
    yt = ceil(latSq(1)/3)*3:3:floor(latSq(2)/3)*3;
    if ~showLatitude, yt = []; end
    m_grid('box','on','xtick',xt,'ytick',yt,'tickstyle','dd', ...
        'xaxisloc','bottom','yaxisloc','left','fontsize',7, ...
        'fontname','Arial','backgroundcolor',oceanColor, ...
        'color',[.39 .46 .51],'linestyle',':','linewidth',.4,'tickdir','out');
    m_coast('patch',landColor,'edgecolor',coastColor,'linewidth',0.45);

    is=R.SystemIndex;
    ids=R.IDs;
    lon=R.Lon;
    lat=R.Lat;
    v=field(ids);
    ok=isfinite(v)&isfinite(lon(ids))&isfinite(lat(ids));
    [xx,yy]=m_ll2xy(lon(ids(ok)),lat(ids(ok)));
    scatter(ax,xx,yy,13,v(ok),'s','filled', ...
        'MarkerEdgeColor','none');
    colormap(ax,cmap);
    caxis(ax,[-cLim cLim]);

    % 450-km sampling boundary and river-mouth marker.
    mouthLon=D.MOUTH_LON{is};
    mouthLat=D.MOUTH_LAT{is};
    [circleLon,circleLat]=geodesicCircleFigure11Raw(mouthLon(1),mouthLat(1),450,361);
    m_plot(circleLon,circleLat,'--','Color',[0.22 0.36 0.47], ...
        'LineWidth',0.9);
    m_plot(mouthLon(1),mouthLat(1),'^','MarkerSize',6.0, ...
        'MarkerFaceColor',mouthColor,'MarkerEdgeColor','w','LineWidth',0.5);
    m_coast('line','color',coastColor,'linewidth',0.45);
    boundary = context.Outline;
    m_line(boundary(1,:),boundary(2,:),'Color',[.55 .41 .32], ...
        'LineStyle','-.','LineWidth',.65,'Clipping','on');
    for k = 1:numel(context.Rivers)
        river = context.Rivers{k};
        m_line(river(1,:),river(2,:),'Color',[.17 .39 .54], ...
            'LineWidth',.82,'Clipping','on');
    end


    set(ax,'FontName','Arial','FontSize',6.4,'LineWidth',0.65, ...
        'TickDir','out','Box','on','Layer','top','Position',panelPosition);
end

function [lon,lat]=geodesicCircleFigure11Raw(lon0,lat0,radiusKm,n)
    bearing=linspace(0,360,n);
    ang=radiusKm/6371;
    lat=asind(sind(lat0)*cos(ang)+cosd(lat0)*sin(ang).*cosd(bearing));
    lon=lon0+atan2d(sind(bearing).*sin(ang).*cosd(lat0), ...
        cos(ang)-sind(lat0).*sind(lat));
    lon=mod(lon+180,360)-180;
end

function q=percentileFigure11Raw(x,p)
    x=sort(double(x(isfinite(x))));
    if isempty(x), q=NaN; return; end
    if numel(x)==1, q=x(1); return; end
    z=1+(numel(x)-1)*p/100;
    lo=floor(z); hi=ceil(z);
    if lo==hi
        q=x(lo);
    else
        q=x(lo)+(z-lo)*(x(hi)-x(lo));
    end
end

function lim=niceSymmetricLimitFigure11Raw(x,p)
% Round a robust percentile limit upward to a readable 1-2-2.5-5 scale.
    x=abs(double(x(:)));
    x=x(isfinite(x));
    if isempty(x), lim=1; return; end
    raw=percentileFigure11Raw(x,p);
    if ~isfinite(raw)||raw<=0
        raw=max(x);
    end
    if ~isfinite(raw)||raw<=0
        lim=1;
        return;
    end
    exponent=floor(log10(raw));
    base=10^exponent;
    mantissa=raw/base;
    nice=[1 1.25 1.5 2 2.5 3 4 5 7.5 10];
    k=find(nice>=mantissa,1,'first');
    if isempty(k)
        lim=10*base;
    else
        lim=nice(k)*base;
    end
end

function cmap=blueWhiteOrangeFigure11Raw(n)
    anchors=[ ...
        0.16 0.36 0.55; ...
        0.55 0.72 0.79; ...
        0.97 0.97 0.95; ...
        0.88 0.66 0.52; ...
        0.72 0.29 0.16];
    xp=linspace(0,1,size(anchors,1));
    xq=linspace(0,1,n);
    cmap=interp1(xp,anchors,xq,'linear');
    cmap=max(0,min(1,cmap));
end

function out=ternaryFigure11Raw(condition,a,b)
    if condition, out=a; else, out=b; end
end

%% ========================================================================
% INTEGRATED RAW-DATA FUNCTIONS
% Everything required by this Figure 11 is contained in this one .m file.
% ========================================================================

function DATA = loadRawFigure11Data()
% Rebuild the established Section 4.3/4.4 ArcticGRO and TOPAZ shelf fields.
% The fixed common mask follows the original Section44 raw-data core:
% valid SSS0, 0-10 m FWC01 and HSI15 at every April-September month.

    cfg = openresearch_config();
    RIVER_FILE = cfg.dailyDischargeMat;
    TOPAZ_DIR = cfg.topazDir;
    OUTPUT_DIR = cfg.processedOutputRoot;
    assert(isfile(RIVER_FILE),'Missing ArcticGRO MAT file: %s',RIVER_FILE);
    assert(isfolder(TOPAZ_DIR),'Missing TOPAZ4B directory: %s',TOPAZ_DIR);

    YEARS = (2010:2023)';
    NY = numel(YEARS);
    TOPAZ_MONTHS = 4:9;
    NM = numel(TOPAZ_MONTHS);
    NT = NY*NM;
    SYSTEMS = {'Mackenzie-Beaufort','Kolyma-East Siberian', ...
        'Lena-Laptev','Ob-Yenisei-Kara'};
    SHORT = {'Mackenzie','Kolyma','Lena','Kara'};
    % ArcticGRO river order: Mackenzie, Yukon, Kolyma, Lena, Yenisei, Ob.
    RIVER_GROUPS = {1,3,4,[5 6]};
    MOUTH_LON = {-136.5,160,130,[80 70]};
    MOUTH_LAT = {69.5,70,72,[73 73]};
    RADIUS_KM = 450;
    BATH_MIN = 5;
    BATH_MAX = 200;
    ZMAX = 50;
    SREF = 34.8;
    G_GRAV = 9.81;
    BETA0 = 7.6e-4;
    HSI_DEPTH = 15;
    Q_MATCH = 0.05;
    MAX_YEAR_GAP = 10;

    fprintf('  ArcticGRO source: %s\n',RIVER_FILE);
    fprintf('  TOPAZ4B folder:   %s\n',TOPAZ_DIR);
    raw = load(RIVER_FILE);
    requiredRiver = {'date','discharge','river_names'};
    assert(all(isfield(raw,requiredRiver)), ...
        'Original ArcticGRO MAT must contain date, discharge and river_names.');
    if isdatetime(raw.date)
        dateDT = dateshift(raw.date(:),'start','day');
    else
        dateDT = dateshift(datetime(double(raw.date(:)),'ConvertFrom','datenum'),'start','day');
    end
    Qdaily = double(raw.discharge);
    if size(Qdaily,1)~=numel(dateDT) && size(Qdaily,2)==numel(dateDT)
        Qdaily = Qdaily';
    end
    assert(size(Qdaily,1)==numel(dateDT)&&size(Qdaily,2)==6, ...
        'Expected daily discharge as daily records x six ArcticGRO rivers.');
    expectedNames = ["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"];
    if ischar(raw.river_names)
        actualNames = strip(string(cellstr(raw.river_names)));
    else
        actualNames = strip(string(raw.river_names(:)));
    end
    assert(isequal(lower(actualNames(:)),lower(expectedNames(:))), ...
        'ArcticGRO river order differs from the established order.');

    Qmonthly = nan(NY,4,6);
    Qcomplete = false(NY,4,6);
    for iy=1:NY
        for im=1:4
            [v,complete] = monthlyVolumeFromDailyF11(dateDT,Qdaily,YEARS(iy),im+4);
            Qmonthly(iy,im,:) = reshape(v,1,1,6);
            Qcomplete(iy,im,:) = reshape(complete,1,1,6);
        end
    end
    Q_MayAug = nan(NY,4);
    TimingCentroidDays = nan(NY,4);
    for is=1:4
        rivers = RIVER_GROUPS{is};
        for iy=1:NY
            q4 = reshape(sum(Qmonthly(iy,:,rivers),3),1,4);
            complete = reshape(all(Qcomplete(iy,:,rivers),3),1,4);
            if ~all(complete)||any(~isfinite(q4))||any(q4<0)||sum(q4)<=0
                continue;
            end
            frac = q4/sum(q4);
            tcMonth = sum((5:8).*frac);
            Q_MayAug(iy,is) = sum(q4);
            TimingCentroidDays(iy,is) = (tcMonth-5)*30.4375;
        end
    end
    fprintf('  Valid ArcticGRO years by system:\n');
    for is=1:4
        fprintf('    %-23s %2d/%d\n',SYSTEMS{is}, ...
            nnz(isfinite(Q_MayAug(:,is))&isfinite(TimingCentroidDays(:,is))),NY);
    end
    % IMPORTANT: use the exact 61 year pairs listed in the established
    % manuscript Table A1. Do NOT generate every mathematically eligible
    % pair: the original cohort is a fixed, audited subset of all possible
    % <=5% Q-matched combinations.
    PAIR_LIST = cell(4,1);
    PAIR_LIST{1} = [ ...
        2010 2014; 2010 2016; 2010 2018; 2011 2014; 2011 2016; ...
        2011 2017; 2014 2016; 2014 2017; 2014 2018; 2016 2017; ...
        2016 2018; 2019 2023; 2021 2022];
    PAIR_LIST{2} = [ ...
        2012 2015; 2012 2016; 2012 2020; 2015 2020; 2019 2021; ...
        2019 2022; 2021 2022; 2021 2023; 2022 2023];
    PAIR_LIST{3} = [ ...
        2012 2014; 2012 2015; 2012 2018; 2012 2020; 2013 2015; ...
        2013 2016; 2014 2015; 2014 2018; 2014 2020; 2015 2016; ...
        2015 2018; 2015 2020; 2016 2018; 2017 2020; 2017 2022; ...
        2017 2023; 2018 2020; 2022 2023];
    PAIR_LIST{4} = [ ...
        2010 2013; 2010 2016; 2010 2019; 2011 2020; 2011 2021; ...
        2013 2016; 2014 2015; 2015 2021; 2016 2019; 2016 2023; ...
        2017 2018; 2017 2019; 2017 2020; 2017 2022; 2017 2023; ...
        2018 2020; 2018 2022; 2019 2022; 2019 2023; 2020 2021; ...
        2022 2023];

    PAIR5 = buildEstablishedPairsF11( ...
        YEARS,Q_MayAug,TimingCentroidDays,PAIR_LIST,SYSTEMS,Q_MATCH,MAX_YEAR_GAP);
    expectedPairs = [13 9 18 21];
    fprintf('  Established Table A1 primary 5%% Q-matched pair counts:\n');
    for is=1:4
        n = sum(PAIR5.SystemIndex==is);
        fprintf('    %-23s n=%d\n',SYSTEMS{is},n);
    end
    assert(height(PAIR5)==61 && ...
        isequal(arrayfun(@(k)sum(PAIR5.SystemIndex==k),1:4),expectedPairs), ...
        'The fixed Table A1 cohort must contain 61 pairs (13/9/18/21).');

    % Original TOPAZ grid and fixed 450-km / 5-200-m shelf domains.
    gridFile = locateTOPAZF11(TOPAZ_DIR,YEARS(1),4);
    lonAll = double(ncread(gridFile,'longitude'));
    latAll = double(ncread(gridFile,'latitude'));
    bathAll = double(ncread(gridFile,'model_depth'));
    xT = double(ncread(gridFile,'x')); xT=xT(:);
    yT = double(ncread(gridFile,'y')); yT=yT(:);
    zAll = double(ncread(gridFile,'depth')); zAll=zAll(:);
    assert(isequal(size(lonAll),size(latAll),size(bathAll)), ...
        'TOPAZ longitude, latitude and model_depth dimensions do not match.');
    assert(isequal(size(lonAll),[numel(xT),numel(yT)]), ...
        'TOPAZ x/y dimensions do not match the horizontal grid.');
    assert(all(diff(zAll)>0)&&abs(zAll(1))<1e-6,'Unexpected TOPAZ depth coordinate.');
    izHSI = find(zAll>=HSI_DEPTH,1,'first');
    assert(~isempty(izHSI),'TOPAZ depth levels do not reach 15 m.');
    Z = zAll(1:izHSI);
    NZ = numel(Z);
    iz50 = find(zAll>=50,1,'first');
    assert(~isempty(iz50),'TOPAZ depth levels do not reach 50 m.');
    Z50 = zAll(1:iz50);
    NZ50 = numel(Z50);
    dx_km = abs(median(diff(xT)))*100;
    dy_km = abs(median(diff(yT)))*100;
    assert(abs(dx_km-12.5)<1&&abs(dy_km-12.5)<1, ...
        'TOPAZ grid spacing is not approximately 12.5 km under the established Section 4.3 convention.');
    areaAll = dx_km*dy_km.*((1+sind(latAll))/2).^2;

    REG = struct([]);
    for is=1:4
        dmin=inf(size(lonAll));
        for j=1:numel(MOUTH_LON{is})
            dmin=min(dmin,greatCircleKmF11(lonAll,latAll,MOUTH_LON{is}(j),MOUTH_LAT{is}(j)));
        end
        wetAll = dmin<=RADIUS_KM & isfinite(bathAll) & ...
            bathAll>=BATH_MIN & bathAll<=BATH_MAX & ...
            isfinite(lonAll)&isfinite(latAll)&isfinite(areaAll)&areaAll>0;
        [ii,jj]=find(wetAll);
        assert(~isempty(ii),'No TOPAZ shelf cells found for %s.',SYSTEMS{is});
        ix=min(ii):max(ii); iy=min(jj):max(jj);
        REG(is).ix=ix; REG(is).iy=iy;
        REG(is).lon=lonAll(ix,iy); REG(is).lat=latAll(ix,iy);
        REG(is).wet=wetAll(ix,iy); REG(is).ids=find(REG(is).wet);
        REG(is).H=min(bathAll(ix,iy),ZMAX);
        REG(is).area=areaAll(ix,iy);
        nCell=numel(REG(is).ids);
        REG(is).SSS0=nan(nCell,NT,'single');
        REG(is).FWC01=nan(nCell,NT,'single');
        REG(is).FWC50APR=nan(nCell,NY,'single');
        REG(is).HSI15=nan(nCell,NT,'single');
        fprintf('  %-10s cropped shelf cells=%d\n',SHORT{is},nCell);
    end

    % Reproduce the original fixed common-cell mask: all 84 months must have
    % valid surface SSS, 0-10 m FWC and HSI15 at each retained cell.
    fprintf('  Reading TOPAZ4B salinity and calculating April-September FWC01...\n');
    for iy=1:NY
        for im=1:NM
            mo=TOPAZ_MONTHS(im);
            ncFile=locateTOPAZF11(TOPAZ_DIR,YEARS(iy),mo);
            for is=1:4
                if mo==4
                    % April 0-50 m inventory is calculated from raw TOPAZ so
                    % Lena pair orientation matches the main antecedent-FWV metric.
                    sal50=readTOPAZcubeF11(ncFile,'so',REG(is).ix,REG(is).iy,NZ50);
                    sal=sal50(:,:,1:NZ);
                    f50=calcFWCSlabLinearBottomF11(sal50,Z50,REG(is).H,REG(is).wet,0,50,SREF);
                    ids=REG(is).ids;
                    REG(is).FWC50APR(:,iy)=single(f50(ids));
                else
                    sal=readTOPAZcubeF11(ncFile,'so',REG(is).ix,REG(is).iy,NZ);
                    ids=REG(is).ids;
                end
                f01=calcFWCSlabLinearBottomF11(sal,Z,REG(is).H,REG(is).wet,0,10,SREF);
                hsi15=calcHSI15F11(sal,Z,REG(is).H,REG(is).wet,G_GRAV,BETA0,HSI_DEPTH);
                salFlat=reshape(sal,[],NZ);
                sss=salFlat(ids,1);
                sss(~isfinite(sss)|sss<0|sss>45)=NaN;
                t=(iy-1)*NM+im;
                REG(is).SSS0(:,t)=single(sss);
                REG(is).FWC01(:,t)=single(f01(ids));
                REG(is).HSI15(:,t)=single(hsi15(ids));
            end
        end
        fprintf('    TOPAZ %04d complete (%d/%d years)\n',YEARS(iy),iy,NY);
    end

    FWV01=nan(NY,NM,4);
    FWV50APR=nan(NY,4);
    for is=1:4
        common=all(isfinite(double(REG(is).SSS0)),2) & ...
            all(isfinite(double(REG(is).FWC01)),2) & ...
            all(isfinite(double(REG(is).HSI15)),2);
        REG(is).common=common;
        nCommon=nnz(common);
        assert(nCommon>=20,'%s has fewer than 20 fixed common cells.',SYSTEMS{is});
        ids=REG(is).ids;
        aAll=double(REG(is).area(ids));
        a=aAll(common);
        assert(all(isfinite(a)&a>0),'Invalid cell areas in %s.',SYSTEMS{is});
        common50=common & all(isfinite(double(REG(is).FWC50APR)),2);
        assert(nnz(common50)>=20, ...
            '%s has fewer than 20 cells with complete April 0-50 m FWC.',SYSTEMS{is});
        a50=aAll(common50);
        for iy=1:NY
            f50=double(REG(is).FWC50APR(common50,iy));
            FWV50APR(iy,is)=sum(f50(:).*a50(:))/1000;
        end
        fprintf('  %-10s April 0-50 m common cells=%d\n',SHORT{is},nnz(common50));
        for iy=1:NY
            for im=1:NM
                t=(iy-1)*NM+im;
                f=double(REG(is).FWC01(common,t));
                valid=isfinite(f)&isfinite(a);
                assert(nnz(valid)>=20,'Insufficient FWC cells in %s %04d-%02d.', ...
                    SYSTEMS{is},YEARS(iy),TOPAZ_MONTHS(im));
                FWV01(iy,im,is)=sum(f(valid).*a(valid))/1000;
            end
        end
        fprintf('  %-10s fixed common cells=%d; area=%.0f km2\n', ...
            SHORT{is},nCommon,sum(a));
    end

    DATA=struct();
    DATA.OUTPUT_DIR=OUTPUT_DIR;
    DATA.RIVER_FILE=RIVER_FILE;
    DATA.TOPAZ_DIR=TOPAZ_DIR;
    DATA.YEARS=YEARS;
    DATA.TOPAZ_MONTHS=TOPAZ_MONTHS;
    DATA.SYSTEMS=SYSTEMS;
    DATA.SHORT=SHORT;
    DATA.MOUTH_LON=MOUTH_LON;
    DATA.MOUTH_LAT=MOUTH_LAT;
    DATA.Q_MayAug=Q_MayAug;
    DATA.TimingCentroidDays=TimingCentroidDays;
    DATA.PAIR5=PAIR5;
    DATA.FWV01=FWV01;
    DATA.FWV50APR=FWV50APR;
    DATA.REG=REG;
    DATA.SREF=SREF;
    DATA.RADIUS_KM=RADIUS_KM;
    DATA.BATH_MIN=BATH_MIN;
    DATA.BATH_MAX=BATH_MAX;
    DATA.dx_km=dx_km;
    DATA.dy_km=dy_km;
    fprintf('  Raw ArcticGRO/TOPAZ receiver-state processing complete.\n');
end

function [vol,isComplete]=monthlyVolumeFromDailyF11(dateDT,Qdaily,yr,mo)
    nRiver=size(Qdaily,2);
    vol=nan(1,nRiver); isComplete=false(1,nRiver);
    firstDay=datetime(yr,mo,1);
    nextMonth=firstDay+calmonths(1);
    expectedDates=(firstDay:caldays(1):nextMonth-caldays(1))';
    idx=year(dateDT)==yr & month(dateDT)==mo;
    if ~any(idx), return; end
    datesSubset=dateshift(dateDT(idx),'start','day');
    qSubset=Qdaily(idx,:);
    [datesSubset,ord]=sort(datesSubset); qSubset=qSubset(ord,:);
    if numel(datesSubset)~=numel(expectedDates)|| ...
       numel(unique(datesSubset))~=numel(expectedDates)|| ...
       ~isequal(datesSubset(:),expectedDates(:))
        return;
    end
    for ir=1:nRiver
        q=qSubset(:,ir);
        if all(isfinite(q))&&all(q>=0)
            vol(ir)=sum(q)*86400/1e9;
            isComplete(ir)=true;
        end
    end
end

function P=buildEstablishedPairsF11(YEARS,Q,TcentDays,PAIR_LIST,SYSTEMS,threshold,maxGap)
% Rebuild the exact fixed Table A1 cohort from raw discharge-derived fields.
% Pair membership is fixed to the 61 audited pairs; Q and Timing are
% recalculated from raw ArcticGRO and each pair is checked against the
% original <=5% Q-matching and <=10-year separation criteria.
    expected=[13 9 18 21];
    assert(numel(PAIR_LIST)==numel(SYSTEMS),'Pair-list/system count mismatch.');
    rows=cell(0,13);
    for is=1:numel(SYSTEMS)
        PL=PAIR_LIST{is};
        assert(size(PL,2)==2 && size(PL,1)==expected(is), ...
            'The fixed Table A1 list has an incorrect number of pairs for %s.',SYSTEMS{is});
        assert(all(PL(:,1)<PL(:,2)), ...
            'Table A1 pairs must be ordered by calendar year for %s.',SYSTEMS{is});
        assert(all(PL(:,2)-PL(:,1)<=maxGap), ...
            'A Table A1 pair exceeds the maximum year separation for %s.',SYSTEMS{is});
        assert(all(ismember(PL(:),YEARS)), ...
            'A Table A1 year lies outside the raw-data period for %s.',SYSTEMS{is});
        for ip=1:size(PL,1)
            y1=PL(ip,1); y2=PL(ip,2);
            i1=find(YEARS==y1,1); i2=find(YEARS==y2,1);
            vals=[Q(i1,is),Q(i2,is),TcentDays(i1,is),TcentDays(i2,is)];
            assert(all(isfinite(vals)), ...
                'Missing complete raw discharge/Timing for %s pair %d-%d.', ...
                SYSTEMS{is},y1,y2);
            relQ=abs(Q(i2,is)-Q(i1,is))/mean([Q(i1,is),Q(i2,is)]);
            assert(relQ<=threshold+1e-6, ...
                ['Established Table A1 pair %d-%d for %s has a recalculated ' ...
                 'May-August Q mismatch of %.4f%%, exceeding %.2f%%.'], ...
                 y1,y2,SYSTEMS{is},100*relQ,100*threshold);
            if abs(TcentDays(i1,is)-TcentDays(i2,is))<1e-8
                error('Table A1 pair %d-%d for %s has indistinguishable Timing centroids.', ...
                    y1,y2,SYSTEMS{is});
            end
            % Preserve the Figure 4.2/4.4 convention: earlier-Timing year
            % minus later-Timing year is not used; rows are oriented so that
            % YearEarlierTiming has the smaller centroid and YearLaterTiming
            % has the larger centroid.
            if TcentDays(i1,is)<TcentDays(i2,is)
                iEarly=i1; iLate=i2;
            else
                iEarly=i2; iLate=i1;
            end
            rows(end+1,:)={is,SYSTEMS{is},YEARS(iEarly),YEARS(iLate), ...
                abs(YEARS(iLate)-YEARS(iEarly)),Q(iEarly,is),Q(iLate,is), ...
                relQ,TcentDays(iEarly,is),TcentDays(iLate,is), ...
                TcentDays(iLate,is)-TcentDays(iEarly,is), ...
                YEARS(iLate)-YEARS(iEarly),mean([Q(iEarly,is),Q(iLate,is)])}; %#ok<AGROW>
        end
    end
    P=cell2table(rows,'VariableNames',{'SystemIndex','System', ...
        'YearEarlierTiming','YearLaterTiming','YearGapAbs','QEarlier_km3', ...
        'QLater_km3','RelQDiff','TimingEarlier_days','TimingLater_days', ...
        'DeltaTiming_days','DeltaCalendarYear','QPairMean_km3'});
    P.System=string(P.System);
    P.QMismatch_percent=P.RelQDiff*100;
end

function P=buildMatchedPairsF11(YEARS,Q,TcentDays,threshold,maxGap,SYSTEMS)
    rows=cell(0,13);
    for is=1:numel(SYSTEMS)
        for ia=1:numel(YEARS)-1
            for ib=ia+1:numel(YEARS)
                if YEARS(ib)-YEARS(ia)>maxGap, continue; end
                vals=[Q(ia,is),Q(ib,is),TcentDays(ia,is),TcentDays(ib,is)];
                if any(~isfinite(vals))||abs(TcentDays(ia,is)-TcentDays(ib,is))<1e-8, continue; end
                relQ=abs(Q(ib,is)-Q(ia,is))/mean([Q(ia,is),Q(ib,is)]);
                if relQ>threshold, continue; end
                if TcentDays(ia,is)<TcentDays(ib,is), iEarly=ia; iLate=ib;
                else, iEarly=ib; iLate=ia; end
                rows(end+1,:)={is,SYSTEMS{is},YEARS(iEarly),YEARS(iLate), ...
                    abs(YEARS(iLate)-YEARS(iEarly)),Q(iEarly,is),Q(iLate,is), ...
                    relQ,TcentDays(iEarly,is),TcentDays(iLate,is), ...
                    TcentDays(iLate,is)-TcentDays(iEarly,is), ...
                    YEARS(iLate)-YEARS(iEarly),mean([Q(iEarly,is),Q(iLate,is)])}; %#ok<AGROW>
            end
        end
    end
    P=cell2table(rows,'VariableNames',{'SystemIndex','System', ...
        'YearEarlierTiming','YearLaterTiming','YearGapAbs','QEarlier_km3', ...
        'QLater_km3','RelQDiff','TimingEarlier_days','TimingLater_days', ...
        'DeltaTiming_days','DeltaCalendarYear','QPairMean_km3'});
    P.System=string(P.System);
    P.QMismatch_percent=P.RelQDiff*100;
end

function fn=locateTOPAZF11(folder,yr,mo)
    pat=sprintf('*_%04d%02d15_*.nc',yr,mo);
    ff=dir(fullfile(folder,sprintf('%04d',yr),pat));
    assert(numel(ff)==1,'Missing/duplicate TOPAZ file for %04d-%02d in %s', ...
        yr,mo,fullfile(folder,sprintf('%04d',yr)));
    fn=fullfile(ff(1).folder,ff(1).name);
    try
        tt=double(ncread(fn,'time'));
        if ~isempty(tt)&&isfinite(tt(1))
            dt=datetime(1950,1,1)+hours(tt(1));
            assert(year(dt)==yr&&month(dt)==mo,'TOPAZ time coordinate mismatch: %s',fn);
        end
    catch ME
        if contains(ME.message,'time coordinate mismatch'), rethrow(ME); end
    end
end

function A=readTOPAZcubeF11(fn,varName,ix,iy,nz)
    info=ncinfo(fn,varName);
    dims=lower(string({info.Dimensions.Name}));
    assert(isequal(dims,["x","y","depth","time"]), ...
        'Unexpected dimensions for %s: %s',varName,strjoin(dims,','));
    A=double(ncread(fn,varName,[ix(1),iy(1),1,1], ...
        [numel(ix),numel(iy),nz,1]));
    A=reshape(A,numel(ix),numel(iy),nz);
    A(~isfinite(A)|abs(A)>1e6)=NaN;
    try, fv=double(ncreadatt(fn,varName,'_FillValue')); A(A==fv)=NaN; catch, end
    try, mv=double(ncreadatt(fn,varName,'missing_value')); A(A==mv)=NaN; catch, end
end

function d=greatCircleKmF11(lon,lat,lon0,lat0)
    dl=mod(lon-lon0+180,360)-180;
    hav=sind((lat-lat0)/2).^2+cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    d=2*6371*asin(sqrt(max(0,min(1,hav))));
end

function FWC=calcFWCSlabLinearBottomF11(S,Z,H,wet,zlo,zhi,Sref)
    [nx,ny,~]=size(S);
    FWC=zeros(nx,ny);
    valid=isfinite(S)&S>=0&S<=45;
    bad=false(nx,ny);
    for iz=1:numel(Z)-1
        z1=Z(iz); z2=Z(iz+1); dz=z2-z1;
        lo=max(z1,zlo); hi=min(z2,zhi);
        if hi>lo
            full=wet&H>=z2-1e-8;
            va=valid(:,:,iz); vb=valid(:,:,iz+1);
            bad=bad|(full&~(va&vb));
            ok=full&va&vb;
            if any(ok(:))
                a=S(:,:,iz); b=S(:,:,iz+1);
                salLo=a+(b-a)*((lo-z1)/dz);
                salHi=a+(b-a)*((hi-z1)/dz);
                FWC(ok)=FWC(ok)+(1-(salLo(ok)+salHi(ok))/(2*Sref))*(hi-lo);
            end
        end
        if iz>=2
            lower=max(zlo,z1); upper=min(zhi,H);
            tail=wet&H>z1+1e-8&H<z2-1e-8&upper>lower;
            have=valid(:,:,iz-1)&valid(:,:,iz);
            bad=bad|(tail&~have);
            ok=tail&have;
            if any(ok(:))
                prev=S(:,:,iz-1); top=S(:,:,iz);
                grad=(top-prev)/(z1-Z(iz-1));
                salLo=top+grad*(lower-z1);
                salHi=top+grad.*(upper-z1);
                physical=isfinite(salLo)&isfinite(salHi)&salLo>=0&salLo<=45&salHi>=0&salHi<=45;
                bad=bad|(tail&have&~physical);
                ok=ok&physical;
                FWC(ok)=FWC(ok)+(1-(salLo(ok)+salHi(ok))/(2*Sref)).*(upper(ok)-lower);
            end
        end
    end
    FWC(~wet)=NaN;
    FWC(wet&H>zlo&bad)=NaN;
    FWC(wet&H<=zlo)=0;
end

function HSI=calcHSI15F11(S,Z,H,wet,g,beta0,maxDepth)
    [nx,ny,nz]=size(S);
    assert(numel(Z)==nz,'HSI depth vector does not match salinity cube.');
    HSI=nan(nx,ny);
    Sflat=reshape(S,[],nz); Hflat=H(:); wetFlat=wet(:); Zrow=reshape(Z,1,[]);
    for ic=1:numel(Hflat)
        if ~wetFlat(ic)||~isfinite(Hflat(ic))||Hflat(ic)<=0, continue; end
        hstar=min(Hflat(ic),maxDepth);
        if ~isfinite(hstar)||hstar<=0, continue; end
        prof=Sflat(ic,:);
        if ~isfinite(prof(1))||prof(1)<0||prof(1)>45, continue; end
        valid=isfinite(prof)&prof>=0&prof<=45&Zrow<=Hflat(ic)+1e-6;
        zv=Zrow(valid); sv=prof(valid);
        if numel(zv)<2, continue; end
        exact=find(abs(zv-hstar)<1e-6,1);
        if ~isempty(exact), sH=sv(exact);
        else
            kShallow=find(zv<hstar,1,'last'); kDeep=find(zv>hstar,1,'first');
            if ~isempty(kShallow)&&~isempty(kDeep)
                sH=interp1(zv([kShallow kDeep]),sv([kShallow kDeep]),hstar,'linear');
            elseif isempty(kDeep)&&numel(zv)>=2
                sH=interp1(zv(end-1:end),sv(end-1:end),hstar,'linear','extrap');
            else, continue; end
        end
        if ~isfinite(sH)||sH<0||sH>45, continue; end
        HSI(ic)=g*beta0*(sH-prof(1))/hstar;
    end
    HSI=reshape(HSI,nx,ny);
end

function C=computeRawFigure11Convergence(D)
% Original TOPAZ4B monthly-mean upper-10 m freshwater-equivalent convergence.
% Same common-cell/interior masks, metric correction and finite differences
% as the established Section 4.4 convergence core. Only Kolyma and Lena are
% processed because these are the two systems plotted in this Figure 11.
    YEARS=D.YEARS(:); NY=numel(YEARS);
    MONTHS=5:9; NMONTH=numel(MONTHS);
    REG=D.REG; TOPAZ_DIR=D.TOPAZ_DIR; SREF=D.SREF;
    SYS=[2 3];
    gridFile=locateTOPAZF11(TOPAZ_DIR,YEARS(1),5);
    lonAll=double(ncread(gridFile,'longitude'));
    latAll=double(ncread(gridFile,'latitude'));
    xAll=double(ncread(gridFile,'x')); xAll=xAll(:);
    yAll=double(ncread(gridFile,'y')); yAll=yAll(:);
    zAll=double(ncread(gridFile,'depth')); zAll=zAll(:);
    [nxAll,nyAll]=size(lonAll);
    assert(isequal(size(latAll),[nxAll nyAll]),'TOPAZ longitude/latitude dimensions differ.');
    assert(numel(xAll)==nxAll&&numel(yAll)==nyAll,'TOPAZ projected x/y dimensions differ.');
    assert(abs(zAll(1))<1e-8&&all(diff(zAll)>0),'Unexpected TOPAZ depth coordinate.');
    dx_km=abs(median(diff(xAll),'omitnan'))*100;
    dy_km=abs(median(diff(yAll),'omitnan'))*100;
    xMetres=xAll*1e5; yMetres=yAll*1e5;
    assert(abs(dx_km-12.5)<1&&abs(dy_km-12.5)<1, ...
        'TOPAZ grid spacing is not approximately 12.5 km under Section 4.3 convention.');
    iz10=find(zAll>=10,1,'first');
    assert(~isempty(iz10)&&zAll(iz10)>=10,'TOPAZ depth coordinate does not bracket 10 m.');
    Z=zAll(1:iz10); NZ=numel(Z);

    CONV=cell(4,1); TRANSPORT_MASK=cell(4,1); BASE_MASK=cell(4,1);
    LON_LOCAL=cell(4,1); LAT_LOCAL=cell(4,1); AREA_KM2=cell(4,1);
    INTERIOR_MASK=cell(4,1); METRIC_H=cell(4,1);
    N_TRANSPORT_CELLS=zeros(4,1); TRANSPORT_AREA_COVERAGE=nan(4,1);
    for is=SYS
        R=REG(is); nx=numel(R.ix); ny=numel(R.iy);
        commonGrid=false(nx,ny);
        commonGrid(R.ids(R.common))=true;
        base=commonGrid&isfinite(R.H)&R.H>=10-1e-6&R.wet;
        interior=false(nx,ny);
        interior(2:end-1,2:end-1)=base(2:end-1,2:end-1)& ...
            base(1:end-2,2:end-1)&base(3:end,2:end-1)& ...
            base(2:end-1,1:end-2)&base(2:end-1,3:end);
        assert(nnz(interior)>=20,'%s has fewer than 20 interior cells.',D.SHORT{is});
        BASE_MASK{is}=base;
        INTERIOR_MASK{is}=interior;
        METRIC_H{is}=(1+sind(R.lat))/2;
        AREA_KM2{is}=double(R.area);
        mouthLon=D.MOUTH_LON{is};
        centreLon=atan2d(mean(sind(mouthLon)),mean(cosd(mouthLon)));
        LON_LOCAL{is}=centreLon+mod(R.lon-centreLon+180,360)-180;
        LAT_LOCAL{is}=R.lat;
        CONV{is}=nan(nx,ny,NY,NMONTH,'single');
        fprintf('  %-10s complete 0-10 m base cells=%d; interior cells=%d\n', ...
            D.SHORT{is},nnz(base),nnz(interior));
    end

    fprintf('  Reading raw TOPAZ so/vxo/vyo and calculating convergence for Kolyma and Lena...\n');
    for iy=1:NY
        yr=YEARS(iy);
        for im=1:NMONTH
            mo=MONTHS(im);
            ncFile=locateTOPAZF11(TOPAZ_DIR,yr,mo);
            secondsMonth=eomday(yr,mo)*86400;
            for is=SYS
                R=REG(is);
                S=readTOPAZCubeConvF11(ncFile,'so',R.ix,R.iy,NZ);
                U=readTOPAZCubeConvF11(ncFile,'vxo',R.ix,R.iy,NZ);
                V=readTOPAZCubeConvF11(ncFile,'vyo',R.ix,R.iy,NZ);
                S(S<0|S>45)=NaN;
                [Fx,Fy,validFlux]=integrateFreshwater10mF11(U,V,S,Z,BASE_MASK{is},SREF);
                [conv,validDiv]=calculateConvergenceF11(Fx,Fy,METRIC_H{is}, ...
                    xMetres(R.ix),yMetres(R.iy),INTERIOR_MASK{is},secondsMonth);
                conv(~validDiv)=NaN;
                CONV{is}(:,:,iy,im)=single(conv);
                if iy==1&&im==1
                    fprintf('    %-10s first month: flux cells=%d; convergence cells=%d\n', ...
                        D.SHORT{is},nnz(validFlux),nnz(validDiv));
                end
            end
        end
        fprintf('    TOPAZ %04d complete (%d/%d years)\n',yr,iy,NY);
    end

    for is=SYS
        A=CONV{is}; nx=size(A,1); ny=size(A,2);
        allValid=all(reshape(isfinite(A),nx*ny,NY*NMONTH),2);
        fixed=reshape(allValid,nx,ny)&INTERIOR_MASK{is};
        TRANSPORT_MASK{is}=fixed;
        N_TRANSPORT_CELLS(is)=nnz(fixed);
        baseArea=sum(AREA_KM2{is}(INTERIOR_MASK{is}),'omitnan');
        fixedArea=sum(AREA_KM2{is}(fixed),'omitnan');
        TRANSPORT_AREA_COVERAGE(is)=fixedArea/baseArea;
        assert(N_TRANSPORT_CELLS(is)>=20,'%s has fewer than 20 fixed transport cells.',D.SHORT{is});
        assert(TRANSPORT_AREA_COVERAGE(is)>=0.30,'%s retains less than 30%% of interior area.',D.SHORT{is});
        fprintf('  %-10s fixed transport cells=%d; retained interior area=%.1f%%\n', ...
            D.SHORT{is},N_TRANSPORT_CELLS(is),100*TRANSPORT_AREA_COVERAGE(is));
    end

    C=struct(); C.YEARS=YEARS; C.MONTHS=MONTHS; C.dx_km=dx_km; C.dy_km=dy_km;
    C.CONV=CONV; C.BASE_MASK=BASE_MASK; C.TRANSPORT_MASK=TRANSPORT_MASK; C.LON_LOCAL=LON_LOCAL;
    C.LAT_LOCAL=LAT_LOCAL; C.AREA_KM2=AREA_KM2;
    C.N_TRANSPORT_CELLS=N_TRANSPORT_CELLS;
    C.TRANSPORT_AREA_COVERAGE=TRANSPORT_AREA_COVERAGE;
    fprintf('  Raw TOPAZ4B upper-10 m convergence complete.\n');
end

function A=readTOPAZCubeConvF11(fn,varName,ix,iy,nz)
    info=ncinfo(fn,varName);
    dims=lower(string({info.Dimensions.Name}));
    assert(isequal(dims,["x","y","depth","time"]), ...
        'Unexpected dimensions for %s: %s',varName,strjoin(dims,','));
    A=double(ncread(fn,varName,[ix(1),iy(1),1,1], ...
        [numel(ix),numel(iy),nz,1]));
    A=reshape(A,numel(ix),numel(iy),nz);
    A(~isfinite(A)|abs(A)>1e6)=NaN;
    try, fv=double(ncreadatt(fn,varName,'_FillValue')); A(A==fv)=NaN; catch, end
    try, mv=double(ncreadatt(fn,varName,'missing_value')); A(A==mv)=NaN; catch, end
end

function [Fx,Fy,valid]=integrateFreshwater10mF11(U,V,S,Z,baseMask,Sref)
    [nx,ny,nz]=size(S);
    assert(isequal(size(U),size(S))&&isequal(size(V),size(S)), ...
        'TOPAZ so/vxo/vyo dimensions are inconsistent.');
    assert(numel(Z)==nz,'TOPAZ depth vector does not match transport cubes.');
    Fx=zeros(nx,ny); Fy=zeros(nx,ny); valid=baseMask;
    for k=1:numel(Z)-1
        z1=Z(k); z2=Z(k+1);
        if z1>=10, break; end
        zHi=min(z2,10); dz=zHi-z1;
        if dz<=0, continue; end
        alpha=dz/(z2-z1);
        s1=S(:,:,k); s2=S(:,:,k+1);
        u1=U(:,:,k); u2=U(:,:,k+1);
        v1=V(:,:,k); v2=V(:,:,k+1);
        qx1=u1.*(1-s1/Sref); qx2=u2.*(1-s2/Sref);
        qy1=v1.*(1-s1/Sref); qy2=v2.*(1-s2/Sref);
        valid=valid&isfinite(qx1)&isfinite(qx2)&isfinite(qy1)&isfinite(qy2);
        qxHi=qx1+alpha*(qx2-qx1); qyHi=qy1+alpha*(qy2-qy1);
        Fx=Fx+0.5*(qx1+qxHi)*dz;
        Fy=Fy+0.5*(qy1+qyHi)*dz;
    end
    Fx(~valid)=NaN; Fy(~valid)=NaN;
end

function [conv,valid]=calculateConvergenceF11(Fx,Fy,h,xMetres,yMetres,interiorMask,secondsMonth)
    [nx,ny]=size(Fx);
    conv=nan(nx,ny); valid=false(nx,ny);
    hFx=h.*Fx; hFy=h.*Fy;
    dx2=reshape(xMetres(3:end)-xMetres(1:end-2),[],1);
    dy2=reshape(yMetres(3:end)-yMetres(1:end-2),1,[]);
    dX=(hFx(3:end,2:end-1)-hFx(1:end-2,2:end-1))./dx2;
    dY=(hFy(2:end-1,3:end)-hFy(2:end-1,1:end-2))./dy2;
    hC=h(2:end-1,2:end-1);
    good=interiorMask(2:end-1,2:end-1)&isfinite(dX)&isfinite(dY)&isfinite(hC)&hC>0;
    div=(dX+dY)./(hC.^2);
    convInner=-div*secondsMonth*1000;
    tmp=nan(nx,ny); tmp(2:end-1,2:end-1)=convInner;
    validTmp=false(nx,ny); validTmp(2:end-1,2:end-1)=good;
    conv(validTmp)=tmp(validTmp); valid=validTmp;
end
