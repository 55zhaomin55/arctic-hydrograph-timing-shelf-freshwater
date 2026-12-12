%% FIGURE 6 | ANTECEDENT FRESHWATER STATE AND TEMPORAL PERSISTENCE
% Combines the original interannual-state heatmaps and temporal-persistence
% analysis into one figure with three panels:
% (a) standardized April FWV anomalies, 2010-2023;
% (b) standardized April-September net FWV changes, 2010-2023;
% (c) detrended correlations between April FWV and monthly FWV (May-Sep).
%
% Data and methods retain the audited original workflow:
%   TOPAZ4B, 2010-2023; 450-km river-mouth radius; 5-200 m bottom-depth mask;
%   upper 0-50 m FWC; Sref=34.8; local-linear bottom extrapolation.
%   Spatial footprint: cells valid in all 84 months under BOTH bottom closures.
%   Area-weighted FWV is calculated on this fixed common footprint.
%   April and April-September anomalies are standardized separately by system.
%   Temporal persistence is Pearson correlation after removing a linear year
%   trend from both annual series. BH-FDR is applied across 20 system-month tests.
%   Raw correlations and correlations controlling cumulative May-to-month Q
%   are retained as command-window diagnostics, not plotted as the same statistic.
%
% April-September change = September FWV minus April FWV. It is not a
% source-tagged river-water contribution or a closed freshwater budget.
%
% Output: one 600-dpi PNG. No CSV/XLSX/PDF/FIG files are generated.

clear; clc; close all;

%% 1. Paths and fixed definitions
cfg = openresearch_config();
OUT = cfg.processedOutputRoot;
previewDir = getenv('RIVER_PP_PNG_DIR');
if ~isempty(previewDir), OUT = previewDir; end
TOPAZ_DIR = cfg.topazDir;
RIVER_FILE = cfg.dailyDischargeMat;

if ~isfolder(OUT), mkdir(OUT); end
assert(isfolder(TOPAZ_DIR),'TOPAZ4 directory not found: %s',TOPAZ_DIR);
assert(isfile(RIVER_FILE),'Unified daily discharge.mat not found: %s',RIVER_FILE);

YEARS = (2010:2023)'; NY = numel(YEARS);
MONTHS = 4:9; NM = numel(MONTHS); NT = NY*NM; NS = 4;
SYSTEMS = {'Mackenzie-Beaufort','Kolyma-East Siberian', ...
           'Lena-Laptev','Ob-Yenisei-Kara'};
SYS_DISPLAY = {'Mackenzie–Beaufort','Kolyma–East Siberian', ...
               'Lena–Laptev','Ob–Yenisei–Kara'};
GROUPS = {1,3,4,[5 6]};
MOUTH_LON = {-136.5,160,130,[80 70]};
MOUTH_LAT = {69.5,70,72,[73 73]};
RADIUS_KM = 450; BATH_MIN = 5; BATH_MAX = 200;
ZMAX = 50; SREF = 34.8; MIN_COMMON_CELLS = 30;
EXPECTED_COMMON = [489;1438;1241;2448];
COLORS = [48 107 149;200 113 76;100 150 135;151 128 171]/255;

%% 2. Read daily river discharge for the cumulative-Q sensitivity diagnostic
D = load(RIVER_FILE,'date','discharge','river_names');
assert(all(isfield(D,{'date','discharge','river_names'})), ...
    'discharge.mat must contain date, discharge and river_names.');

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
    'Daily discharge dates contain invalid, duplicate, or unordered values.');
expectedRivers = ["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"];
assert(isequal(lower(strip(string(D.river_names(:)))),lower(expectedRivers)), ...
    'Unexpected river order in unified discharge.mat.');

% Monthly volumes are accepted only with complete daily coverage.
% Q_CUM columns correspond to May, May-Jun, May-Jul, May-Aug, and the
% May-Aug seasonal total used for the September endpoint.
Q_CUM = nan(NY,5,NS);
for s = 1:NS
    for yi = 1:NY
        monthlyByRiver = nan(4,numel(GROUPS{s}));
        complete = true;
        for mm = 1:4
            mo = mm+4;
            yr = YEARS(yi);
            inMonth = year(dateDaily)==yr & month(dateDaily)==mo;
            nCalendar = eomday(yr,mo);
            for rr = 1:numel(GROUPS{s})
                riverCol = GROUPS{s}(rr);
                valid = inMonth & isfinite(Qdaily(:,riverCol)) & Qdaily(:,riverCol)>=0;
                if nnz(valid)~=nCalendar
                    complete = false;
                    break;
                end
                monthlyByRiver(mm,rr) = sum(Qdaily(valid,riverCol))*86400/1e9;
            end
            if ~complete, break; end
        end
        if complete
            monthly = sum(monthlyByRiver,2);
            Q_CUM(yi,:,s) = [cumsum(monthly)' sum(monthly)];
        end
    end
end

%% 3. Read TOPAZ4B reference grid and define the four shelf domains
f0 = locateTOPAZ(TOPAZ_DIR,2010,4);
lonAll = double(ncread(f0,'longitude'));
latAll = double(ncread(f0,'latitude'));
bathy = double(ncread(f0,'model_depth'));
x = double(ncread(f0,'x'));
y = double(ncread(f0,'y'));
zAll = double(ncread(f0,'depth')); zAll = zAll(:);

assert(isequal(size(lonAll),size(latAll),size(bathy)), ...
    'TOPAZ longitude, latitude and bathymetry dimensions differ.');
assert(isequal(size(lonAll),[numel(x) numel(y)]), ...
    'TOPAZ projected x/y dimensions do not match the geographic grid.');

nzUse = find(zAll>=ZMAX,1,'first');
assert(~isempty(nzUse) && nzUse>=2 && abs(zAll(1))<1e-6, ...
    'TOPAZ depth levels must start at 0 m and extend to at least 50 m.');
Z = zAll(1:nzUse);

dxKm = abs(median(diff(x)))*100;
dyKm = abs(median(diff(y)))*100;
assert(dxKm>0 && dyKm>0 && dxKm<100 && dyKm<100, ...
    'Unexpected TOPAZ x/y spacing; check projected coordinate units.');
AREA = dxKm*dyKm*((1+sind(latAll))/2).^2; % km^2

REG = struct([]);
for s = 1:NS
    dmin = inf(size(lonAll));
    for j = 1:numel(MOUTH_LON{s})
        dmin = min(dmin,gcKm(lonAll,latAll,MOUTH_LON{s}(j),MOUTH_LAT{s}(j)));
    end
    wet = dmin<=RADIUS_KM & isfinite(bathy) & ...
          bathy>=BATH_MIN & bathy<=BATH_MAX & ...
          isfinite(lonAll) & isfinite(latAll);
    [ii,jj] = find(wet);
    assert(~isempty(ii),'No eligible shelf cells for %s.',SYSTEMS{s});

    REG(s).ix = min(ii):max(ii);
    REG(s).iy = min(jj):max(jj);
    ix = REG(s).ix; iy = REG(s).iy;
    REG(s).wet = wet(ix,iy);
    REG(s).ids = find(REG(s).wet);
    REG(s).bottom = min(bathy(ix,iy),ZMAX);
    REG(s).area = AREA(ix,iy);
    REG(s).FWC_constant = nan(numel(REG(s).ids),NT,'single');
    REG(s).FWC_linear = nan(numel(REG(s).ids),NT,'single');
    fprintf('%-25s candidate shelf cells: %d\n',SYSTEMS{s},numel(REG(s).ids));
end

%% 4. Recalculate FWC for all 84 monthly fields
for yi = 1:NY
    for mi = 1:NM
        yr = YEARS(yi); mo = MONTHS(mi);
        fn = locateTOPAZ(TOPAZ_DIR,yr,mo);
        t = (yi-1)*NM + mi;
        for s = 1:NS
            ix = REG(s).ix; iy = REG(s).iy;
            sal = readTOPAZcube(fn,'so',ix,iy,nzUse);
            fwcA = calcFWCConstantBottom(sal,Z,REG(s).bottom,REG(s).wet,SREF);
            fwcL = calcFWCLinearBottom(sal,Z,REG(s).bottom,REG(s).wet,SREF);
            REG(s).FWC_constant(:,t) = single(fwcA(REG(s).ids));
            REG(s).FWC_linear(:,t) = single(fwcL(REG(s).ids));
        end
    end
    fprintf('TOPAZ4B FWC calculation: %d (%d/%d)\n',YEARS(yi),yi,NY);
end

%% 5. Fixed 84-month footprint and area-weighted FWV
FWV = nan(NY,NM,NS);
FWV_CONSTANT = nan(NY,NM,NS);
COMMON_N = zeros(NS,1);
COMMON_AREA = nan(NS,1);

for s = 1:NS
    FA = double(REG(s).FWC_constant);
    FL = double(REG(s).FWC_linear);
    common = all(isfinite(FA),2) & all(isfinite(FL),2);
    COMMON_N(s) = nnz(common);
    assert(COMMON_N(s)>=MIN_COMMON_CELLS, ...
        'Too few joint 84-month cells for %s.',SYSTEMS{s});

    aAll = REG(s).area(REG(s).ids);
    a = aAll(common);
    assert(all(isfinite(a)&a>0),'Invalid TOPAZ cell area in %s.',SYSTEMS{s});
    COMMON_AREA(s) = sum(a);

    valsLinear = (a'*FL(common,:))/1000;   % km^3; primary local-linear closure
    valsConstant = (a'*FA(common,:))/1000; % km^3; alternative closure
    FWV(:,:,s) = reshape(valsLinear,NM,NY)';
    FWV_CONSTANT(:,:,s) = reshape(valsConstant,NM,NY)';

    fprintf(['%-25s common cells=%d; area=%.0f km^2; ' ...
        'maximum bottom-closure difference=%.4f km^3\n'], ...
        SYSTEMS{s},COMMON_N(s),COMMON_AREA(s), ...
        max(abs(valsLinear-valsConstant)));
end

assert(isequal(COMMON_N,EXPECTED_COMMON), ...
    ['Joint 84-month TOPAZ mask counts differ from the audited values. ' ...
     'Check TOPAZ source files and both vertical-closure validity rules.']);

%% 6. Annual April inventory and April-September net-change anomalies
APRIL_FWV = reshape(FWV(:,1,:),NY,NS);
SEPTEMBER_FWV = reshape(FWV(:,6,:),NY,NS);
DELTA_FWV = SEPTEMBER_FWV - APRIL_FWV;

Z_APRIL = nan(NS,NY);
Z_DELTA = nan(NS,NY);
for s = 1:NS
    sdA = std(APRIL_FWV(:,s),0,'omitnan');
    sdD = std(DELTA_FWV(:,s),0,'omitnan');
    assert(isfinite(sdA)&&sdA>0&&isfinite(sdD)&&sdD>0, ...
        'Zero or invalid interannual variability in %s.',SYSTEMS{s});
    Z_APRIL(s,:) = ((APRIL_FWV(:,s)-mean(APRIL_FWV(:,s),'omitnan'))/sdA)';
    Z_DELTA(s,:) = ((DELTA_FWV(:,s)-mean(DELTA_FWV(:,s),'omitnan'))/sdD)';
end

%% 7. Temporal persistence: raw, detrended, and Q-controlled correlations
PERSIST_ROWS = cell(NS*5,11);
row = 0;
for s = 1:NS
    April = FWV(:,1,s);
    for k = 1:5
        later = FWV(:,k+1,s);  % May-September
        qcum = Q_CUM(:,k,s);

        [rRaw,pRaw,nRaw] = pearsonNoToolbox(April,later);
        [rDet,pDet,nDet] = partialPearson(April,later,double(YEARS));
        [rQ,pQ,nQ] = partialPearson(April,later,qcum);

        row = row+1;
        PERSIST_ROWS(row,:) = {string(SYSTEMS{s}),k+4,nRaw, ...
            rRaw,pRaw,rDet,pDet,nDet,rQ,pQ,nQ};
    end
end

PERSIST = cell2table(PERSIST_ROWS,'VariableNames', ...
    {'System','Month','N_Raw','R_Raw','P_Raw', ...
     'R_Detrended','P_Detrended','N_Detrended', ...
     'R_ControlCumulativeQ','P_ControlCumulativeQ','N_ControlCumulativeQ'});
PERSIST.Q_BH_FDR_Raw = bhAdjust(PERSIST.P_Raw);
PERSIST.Q_BH_FDR_Detrended = bhAdjust(PERSIST.P_Detrended);
PERSIST.Significant_FDR05_Detrended = ...
    isfinite(PERSIST.Q_BH_FDR_Detrended) & PERSIST.Q_BH_FDR_Detrended<0.05;

%% 8. Print concise audit summaries in the Command Window (no CSV output)
fprintf('\nFIXED 84-MONTH TOPAZ FOOTPRINT\n');
for s = 1:NS
    fprintf('%-25s common cells=%d; area=%.0f km^2\n', ...
        SYS_DISPLAY{s},COMMON_N(s),COMMON_AREA(s));
end

fprintf('\nTEMPORAL PERSISTENCE: DETRENDED APRIL-MONTHLY FWV CORRELATIONS\n');
fprintf('%-25s %5s %4s %9s %9s %9s\n', ...
    'River-shelf system','Month','n','r_det','p_det','q_BH-FDR');
fprintf('%s\n',repmat('-',1,70));
for k = 1:height(PERSIST)
    fprintf('%-25s %5s %4d %9.3f %9.4f %9.4f\n', ...
        char(PERSIST.System(k)),monthName(PERSIST.Month(k)), ...
        PERSIST.N_Detrended(k),PERSIST.R_Detrended(k), ...
        PERSIST.P_Detrended(k),PERSIST.Q_BH_FDR_Detrended(k));
end

fprintf('\nCUMULATIVE-RUNOFF-CONTROLLED CORRELATIONS (diagnostic only)\n');
fprintf('%-25s %5s %4s %9s %9s\n', ...
    'River-shelf system','Month','n','r_Qctrl','p_Qctrl');
fprintf('%s\n',repmat('-',1,59));
for k = 1:height(PERSIST)
    fprintf('%-25s %5s %4d %9.3f %9.4f\n', ...
        char(PERSIST.System(k)),monthName(PERSIST.Month(k)), ...
        PERSIST.N_ControlCumulativeQ(k), ...
        PERSIST.R_ControlCumulativeQ(k),PERSIST.P_ControlCumulativeQ(k));
end

%% 9. Combined three-panel Figure 6
INK = [41 52 61]/255;
GRID = [215 222 227]/255;
CM = divergingLocal(257);
L = max(2.5,ceil(max(abs([Z_APRIL(:);Z_DELTA(:)]))*2)/2);

fig = figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[1.5 1.5 22.0 13.2],'InvertHardcopy','off');

% Top row: two compact interannual heatmaps.
ax1 = axes('Parent',fig,'Units','normalized','Position',[.175 .622 .345 .295]);
ax2 = axes('Parent',fig,'Units','normalized','Position',[.550 .622 .345 .295]);

yrTicks = [2010 2013 2016 2019 2023];
yrPos = arrayfun(@(v)find(YEARS==v,1),yrTicks);

for k = 1:2
    if k==1
        ax = ax1;
        ZP = Z_APRIL;
        panelTitle = '(a) April FWV anomaly';
    else
        ax = ax2;
        ZP = Z_DELTA;
        panelTitle = '(b) Apr–Sep FWV change anomaly';
    end

    imagesc(ax,ZP,[-L L]);
    colormap(ax,CM);
    set(ax,'YDir','reverse','YTick',1:NS, ...
        'YTickLabel',repmat({''},1,NS), ...
        'XTick',yrPos,'XTickLabel',cellstr(string(yrTicks)), ...
        'TickLength',[0 0],'FontName','Arial','FontSize',8.0, ...
        'LineWidth',.75,'XColor',INK,'YColor',INK, ...
        'Box','on','Layer','top');
    xlim(ax,[.5 NY+.5]); ylim(ax,[.5 NS+.5]);
    title(ax,panelTitle,'FontName','Arial','FontSize',9.2, ...
        'FontWeight','bold','Color',INK);
end
ax1.YTickLabel = SYS_DISPLAY;
ax1.YAxis.FontSize = 8;
ax1.YAxis.FontWeight ='bold';

% Shared colour bar for both standardized heatmaps.
cb = colorbar(ax2,'eastoutside');
set(ax2,'Units','normalized','Position',[.550 .622 .345 .295]);
cb.Units = 'normalized';
cb.Position = [.914 .622 .014 .295];
cb.FontName = 'Arial'; cb.FontSize = 7.5;
cb.Color = INK; cb.LineWidth = .6;
cb.Ticks = unique([-L 0 L]);
cb.Label.String = 'Anomaly (z)';
cb.Label.FontName = 'Arial'; cb.Label.FontSize = 7.5;
cb.Label.Color = INK;

% Bottom row: April-to-month temporal persistence.
ax3 = axes('Parent',fig,'Units','normalized','Position',[.175 .102 .720 .436]);
set(ax3,'FontName','Arial','FontSize',8.5,'LineWidth',.8, ...
    'XColor',INK,'YColor',INK,'Box','off','TickDir','out', ...
    'GridAlpha',.20,'GridColor',GRID,'Layer','top');
hold(ax3,'on'); grid(ax3,'on');

for s = 1:NS
    rval = nan(1,5);
    sig = false(1,5);
    for k = 1:5
        idx = find(PERSIST.System==string(SYSTEMS{s}) & ...
                   PERSIST.Month==k+4,1);
        assert(~isempty(idx),'Missing persistence result for %s month %d.', ...
            SYSTEMS{s},k+4);
        rval(k) = PERSIST.R_Detrended(idx);
        sig(k) = PERSIST.Q_BH_FDR_Detrended(idx)<0.05;
    end

    plot(ax3,5:9,rval,'-o','Color',COLORS(s,:), ...
        'LineWidth',1.65,'MarkerSize',5.0,'MarkerFaceColor','w', ...
        'MarkerEdgeColor',COLORS(s,:),'HandleVisibility','off');

    for k = 1:5
        if sig(k) && isfinite(rval(k))
            plot(ax3,k+4,rval(k),'*','Color',COLORS(s,:), ...
                'MarkerSize',9,'LineWidth',1.2,'HandleVisibility','off');
        end
    end

    plot(ax3,nan,nan,'-o','Color',COLORS(s,:), ...
        'MarkerFaceColor','w','MarkerEdgeColor',COLORS(s,:), ...
        'LineWidth',1.65,'MarkerSize',5.0,'DisplayName',SYS_DISPLAY{s});
end

plot(ax3,nan,nan,'*','Color',INK,'MarkerSize',8.5,'LineWidth',1.2, ...
    'DisplayName','q < 0.05 (BH-FDR)');

yline(ax3,0,':','Color',[.52 .58 .62],'LineWidth',1.0,'HandleVisibility','off');
set(ax3,'XTick',5:9,'XTickLabel',{'May','June','July','August','September'}, ...
    'XLim',[4.8 9.2],'YLim',[-0.5 1.02],'YTick',[-0.5 0 0.5 1.0]);
ylabel(ax3,'April–monthly FWV correlation (r)', ...
    'FontName','Arial','FontSize',9.0,'Color',INK);

title(ax3,'(c) Detrended FWV persistence','FontName','Arial','FontSize',9.2, ...
    'FontWeight','bold','Color',INK);

lgd = legend(ax3,'Location','southwest','NumColumns',2,'Box','off', ...
    'FontName','Arial','FontSize',7.5);
lgd.AutoUpdate = 'off';
lgd.ItemTokenSize = [14 10];

drawnow;
OUTPNG = fullfile(OUT,'Figure6_AntecedentFWV_StateAndPersistence_REVISED.png');
exportOptions = {'Resolution',600,'BackgroundColor','white'};
if ~verLessThan('matlab','25.1'), exportOptions = [exportOptions, {'Padding',45}]; end
exportgraphics(fig,OUTPNG,exportOptions{:});

figureDataDir = fullfile(cfg.processedOutputRoot,'Figure6');
if ~isfolder(figureDataDir), mkdir(figureDataDir); end
savefig(fig,fullfile(figureDataDir,'Figure6.fig'));


fprintf('\nFigure 6 saved: %s\n',OUTPNG);
fprintf('No CSV, XLSX, PDF or FIG files are generated.\n');

%% LOCAL FUNCTIONS
function fn=locateTOPAZ(folder,yr,mo)
    ff=dir(fullfile(folder,sprintf('%04d',yr),sprintf('*_%04d%02d15_*.nc',yr,mo)));
    assert(numel(ff)==1,'Missing/duplicate TOPAZ4B %04d-%02d in %s',yr,mo,folder);
    fn=fullfile(ff(1).folder,ff(1).name);
    t=double(ncread(fn,'time'));
    d=datetime(1950,1,1)+hours(t(1));
    assert(year(d)==yr&&month(d)==mo,'TOPAZ timestamp mismatch: %s',fn);
end

function d=gcKm(lon,lat,lon0,lat0)
    dl=mod(lon-lon0+180,360)-180;
    h=sind((lat-lat0)/2).^2+cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    d=2*6371*asin(sqrt(max(0,min(1,h))));
end

function S=readTOPAZcube(fn,name,ix,iy,nz)
    S=double(ncread(fn,name,[ix(1) iy(1) 1 1], ...
        [numel(ix) numel(iy) nz 1]));
    S=reshape(S,numel(ix),numel(iy),nz);
    S(~isfinite(S)|abs(S)>1e10)=NaN;
end

function FWC=calcFWCConstantBottom(S,Z,H,wet,Sref)
    [nx,ny,~]=size(S); FWC=zeros(nx,ny);
    valid=isfinite(S)&S>=0&S<=45;
    bad=wet&~valid(:,:,1);
    for k=1:numel(Z)-1
        dz=max(0,min(H,Z(k+1))-Z(k));
        active=wet&dz>1e-8;
        full=active&H>=Z(k+1)-1e-8;
        part=active&~full;
        a=S(:,:,k); b=S(:,:,k+1);
        va=valid(:,:,k); vb=valid(:,:,k+1);
        bad=bad|(full&~(va&vb))|(part&~va);
        ok=full&va&vb;
        FWC(ok)=FWC(ok)+(1-(a(ok)+b(ok))/(2*Sref)).*dz(ok);
        ok=part&va;
        FWC(ok)=FWC(ok)+(1-a(ok)/Sref).*dz(ok);
    end
    FWC(~(wet&~bad&H>0))=NaN;
end

function FWC=calcFWCLinearBottom(S,Z,H,wet,Sref)
    [nx,ny,~]=size(S); FWC=zeros(nx,ny);
    valid=isfinite(S)&S>=0&S<=45;
    bad=wet&~valid(:,:,1);
    for k=1:numel(Z)-1
        full=wet&H>=Z(k+1)-1e-8;
        bad=bad|(full&~(valid(:,:,k)&valid(:,:,k+1)));
        ok=full&valid(:,:,k)&valid(:,:,k+1);
        a=S(:,:,k); b=S(:,:,k+1);
        FWC(ok)=FWC(ok)+(1-(a(ok)+b(ok))/(2*Sref))*(Z(k+1)-Z(k));
    end

    tailMissing=false(nx,ny); tailOut=false(nx,ny);
    for k=2:numel(Z)-1
        tail=wet&H>Z(k)+1e-8&H<Z(k+1)-1e-8;
        have=valid(:,:,k-1)&valid(:,:,k);
        tailMissing=tailMissing|(tail&~have);
        delta=H-Z(k);
        prev=S(:,:,k-1); top=S(:,:,k);
        gradient=(top-prev)/(Z(k)-Z(k-1));
        sBottom=top+gradient.*delta;
        physical=isfinite(sBottom)&sBottom>=0&sBottom<=45;
        tailOut=tailOut|(tail&have&~physical);
        ok=tail&have&physical;
        fTop=1-top/Sref; fBottom=1-sBottom/Sref;
        FWC(ok)=FWC(ok)+.5*(fTop(ok)+fBottom(ok)).*delta(ok);
    end
    bad=bad|tailMissing|tailOut;
    FWC(~(wet&~bad&H>0))=NaN;
end

function [r,p,n]=pearsonNoToolbox(x,y)
    x=double(x(:)); y=double(y(:));
    ok=isfinite(x)&isfinite(y);
    n=nnz(ok); r=NaN; p=NaN;
    if n<5, return; end
    x=x(ok); y=y(ok);
    if std(x)<=1e-12||std(y)<=1e-12, return; end
    cc=corrcoef(x,y); r=cc(1,2);
    if abs(r)>=1, p=0; return; end
    t2=(n-2)*r^2/max(eps,1-r^2);
    p=betainc((n-2)/(n-2+t2),(n-2)/2,.5);
end

function [r,p,n]=partialPearson(x,y,z)
    x=double(x(:)); y=double(y(:)); z=double(z(:));
    ok=isfinite(x)&isfinite(y)&isfinite(z);
    n=nnz(ok); r=NaN; p=NaN;
    if n<6, return; end
    Z=[ones(n,1) z(ok)];
    ex=x(ok)-Z*(Z\x(ok));
    ey=y(ok)-Z*(Z\y(ok));
    if std(ex)<=1e-12||std(ey)<=1e-12, return; end
    cc=corrcoef(ex,ey); r=cc(1,2);
    if abs(r)>=1, p=0; return; end
    t2=(n-3)*r^2/max(eps,1-r^2);
    p=betainc((n-3)/(n-3+t2),(n-3)/2,.5);
end

function q=bhAdjust(p)
    p=double(p(:)); q=nan(size(p));
    ok=isfinite(p); pv=p(ok); m=numel(pv);
    if m==0, return; end
    [ps,ord]=sort(pv);
    qs=ps.*m./(1:m)';
    for k=m-1:-1:1, qs(k)=min(qs(k),qs(k+1)); end
    qs=min(qs,1);
    tmp=nan(m,1); tmp(ord)=qs; q(ok)=tmp;
end

function name=monthName(m)
    names={'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'};
    name=names{m};
end

function cm=divergingLocal(n)
    b=[53 106 155]/255; w=[.98 .98 .97]; r=[190 100 78]/255;
    cm=interp1([1 (n+1)/2 n],[b;w;r],(1:n)');
end
