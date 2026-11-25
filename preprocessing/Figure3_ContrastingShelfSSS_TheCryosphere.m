%% FIGURE 3 | COMPARABLE RIVER INPUTS, CONTRASTING SHELF SALINITY
% The Cryosphere - publication-style Figure 3 (a-c).
% Plot styling is updated; all scientific calculations and thresholds are unchanged.
% River input: unified daily ArcticGRO discharge.mat (Phase 2 authority).
% SSS input: original ESA CCI v5.5 September NetCDF files.
% (a) Kolyma 2019 vs 2022 May-Aug input totals
% (b) 2022 minus 2019 September SSS, exact same valid satellite pixels
% (c) Four-system distributions of SSS difference for input-matched years
% No earlier STEP, figure CSV or cache is read.
% MATLAB R2020b+; M_Map is needed for the ocean map.
% Research inference: volume-matched years can differ in SSS; this does
% NOT establish that hydrograph timing caused the salinity difference.
clear; clc; close all;

%% --- 1. Fixed paths and reproducible thresholds -----------------------
cfg = openresearch_config();
OUT=fullfile(cfg.processedOutputRoot,'Figure3');
if ~isfolder(OUT),mkdir(OUT);end
RIVER=cfg.dailyDischargeMat;
ESA=cfg.esaDir;
BASIN=cfg.kolymaBasinMat;
assert(isfile(RIVER),'ArcticGRO source not found: %s',RIVER);
assert(isfolder(ESA),'ESA CCI folder not found: %s',ESA);
assert(exist('m_proj','file')==2 && exist('m_coast','file')==2, ...
    'M_Map not on MATLAB path.');

YEARS=(2010:2023)'; NY=numel(YEARS);
CASE_YEARS=[2019 2022];
RADIUS_KM=450; STABLE=.60; MIN_PIX=12; MIN_COVER=.45;
MATCH_REL_Q=.05; MAX_YEAR_GAP=10;
GROUPS={1,3,4,[5 6]};
% River basin/system names; geographic shelf domains remain unchanged.
SYSTEMS={'Mackenzie-Beaufort','Kolyma-East Siberian', ...
         'Lena-Laptev','Ob-Yenisei-Kara'};
SHORT={'Mackenzie–Beaufort','Kolyma–East Siberian', ...
       'Lena–Laptev','Ob–Yenisei–Kara'};
MOUTH_LON=[-136.5 160 130 80 70];
MOUTH_LAT=[69.5 70 72 73 73];
COL=[48 107 149;200 113 76;100 150 135;151 128 171]/255;
C.ink=[43 52 61]/255; C.muted=[99 112 123]/255;
C.ocean=[236 245 250]/255;C.land=[247 246 243]/255;
C.coast=[124 139 148]/255;

%% --- 2. Unified daily river discharge -------------------------------
% The authoritative input is the daily discharge.mat. Monthly volumes are
% derived here directly from finite, non-negative daily observations.
% A/P/blank flags are retained as provenance and are NOT used to discard
% finite values. No missing-day interpolation or coverage rescaling is used.
D=load(RIVER,'date','discharge','river_names','flag_code');
assert(isfield(D,'date') && isfield(D,'discharge') && ...
       isfield(D,'river_names'),'discharge.mat is missing required variables');
assert(size(D.discharge,2)==6 && size(D.discharge,1)==numel(D.date), ...
       'Unexpected daily ArcticGRO discharge dimensions');
rn=lower(strtrim(string(D.river_names(:))));
expectedRivers=lower(["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"]);
assert(isequal(rn,expectedRivers), ...
       'ArcticGRO river order differs from expected six-river order');

% D.date is MATLAB serial date number (datenum).
dateDaily=dateshift(datetime(double(D.date(:)), ...
    'ConvertFrom','datenum'),'start','day');
assert(all(diff(dateDaily)>days(0)), ...
       'Daily dates are not strictly increasing or contain duplicates');
if any(diff(dateDaily)~=days(1))
    warning('discharge.mat contains gaps in the daily date sequence; incomplete months will be excluded.');
end

dailyQ=double(D.discharge);
validQ=isfinite(dailyQ)&dailyQ>=0;
monthly_volume_km3=nan(NY,12,6);
monthly_coverage=zeros(NY,12,6);

for iy=1:NY
    yr=YEARS(iy);
    for im=1:12
        inMonth=year(dateDaily)==yr & month(dateDaily)==im;
        expectedDays=eomday(yr,im);
        if ~any(inMonth),continue;end

        validCount=sum(validQ(inMonth,:),1);
        monthly_coverage(iy,im,:)=reshape(validCount/expectedDays,1,1,6);

        % Only complete calendar months enter the primary analysis.
        % Finite non-negative values are summed without interpolation.
        if nnz(inMonth)==expectedDays
            for ir=1:6
                if all(validQ(inMonth,ir))
                    monthly_volume_km3(iy,im,ir)= ...
                        sum(dailyQ(inMonth,ir))*86400/1e9;
                end
            end
        end
    end
end

% Aggregate the five studied rivers into four river-shelf systems.
% Kara is the sum of Yenisei and Ob monthly volumes.
Q=nan(NY,4);
for iy=1:NY
    for s=1:4
        q=reshape(monthly_volume_km3(iy,5:8,GROUPS{s}),4,[]);
        cov=reshape(monthly_coverage(iy,5:8,GROUPS{s}),4,[]);
        if all(isfinite(q(:))) && all(q(:)>=0) && ...
                all(isfinite(cov(:))) && all(cov(:)>=1-1e-6)
            Q(iy,s)=sum(q(:));
        end
    end
end
ia=find(YEARS==CASE_YEARS(1),1); ib=find(YEARS==CASE_YEARS(2),1);
qc=Q([ia ib],2);
assert(all(isfinite(qc)),'Kolyma selected river years are incomplete');
qDiffPct=100*abs(diff(qc))/mean(qc);

%% --- 3. Original ESA CCI September products (one fixed 450-km domain) --
% IMPORTANT: exact file version matches earlier Kolyma/Fig3 source code:
% ...-fv5.5.nc. Verify product version against manuscript before writing.
G=readSeptemberOriginal(ESA,YEARS,MOUTH_LON,MOUTH_LAT,RADIUS_KM);
np=numel(G.lon);A=double(G.sss);
REF=false(np,4);ANOM=nan(NY,4);VALID_PIX=zeros(NY,4);
CLIM=mean(A,2,'omitnan');
for s=1:4
    REF(:,s)=G.roi(:,s)&sum(isfinite(A),2)>=ceil(STABLE*NY);
    nRef=nnz(REF(:,s));
    for iy=1:NY
        ok=REF(:,s)&isfinite(A(:,iy))&isfinite(CLIM);
        VALID_PIX(iy,s)=nnz(ok);
        if nRef>0 && nnz(ok)>=MIN_PIX && nnz(ok)/nRef>=MIN_COVER
            ANOM(iy,s)=mean(A(ok,iy)-CLIM(ok));
        end
    end
end

% Kolyma satellite difference uses IDENTICAL pixels in both years.
COMMON=REF(:,2)&isfinite(A(:,ia))&isfinite(A(:,ib));
assert(nnz(COMMON)>=MIN_PIX,'Kolyma pair has too few common ESA pixels');
mapLon=G.lon(COMMON);mapLat=G.lat(COMMON);
mapDelta=A(COMMON,ib)-A(COMMON,ia);
caseMeanDelta=mean(mapDelta);
fprintf('Kolyma %d vs %d: input difference %.2f%%, mean SSS difference %+.3f PSU, %d common ESA pixels\n', ...
    CASE_YEARS(1),CASE_YEARS(2),qDiffPct,caseMeanDelta,nnz(COMMON));

%% --- 4. All four systems: matched input, common-pixel SSS --------------
% Pairs are descriptive and share years (NOT independent experiments).
PAIR=table();
for s=1:4
    for iy=1:NY-1
        for jy=iy+1:NY
            if YEARS(jy)-YEARS(iy)>MAX_YEAR_GAP,continue;end
            if ~all(isfinite([Q(iy,s),Q(jy,s),ANOM(iy,s),ANOM(jy,s)])),continue;end
            relQ=abs(Q(jy,s)-Q(iy,s))/mean([Q(jy,s) Q(iy,s)]);
            if relQ>MATCH_REL_Q,continue;end
            both=REF(:,s)&isfinite(A(:,iy))&isfinite(A(:,jy));
            if nnz(both)<MIN_PIX,continue;end
            dSSS=mean(A(both,jy)-A(both,iy));
            entry=table(s,string(SYSTEMS{s}),YEARS(iy),YEARS(jy), ...
                Q(iy,s),Q(jy,s),relQ,nnz(both),dSSS,abs(dSSS), ...
                'VariableNames',{'SystemIndex','System','YearA','YearB', ...
                'RiverInputA_km3','RiverInputB_km3','RelQDiff','CommonPixels', ...
                'SSSDiff_PSU','AbsSSSDiff_PSU'});
            PAIR=[PAIR;entry]; %#ok<AGROW>
        end
    end
end
assert(height(PAIR)>0,'No matched year pairs: check inputs/thresholds');
actualCounts=zeros(1,4);
for s=1:4
    actualCounts(s)=nnz(PAIR.SystemIndex==s);
end
fprintf('Matched pairs by system [Mackenzie Kolyma Lena Kara]: %d %d %d %d\n', ...
    actualCounts(1),actualCounts(2),actualCounts(3),actualCounts(4));
if ~isequal(actualCounts,[13 9 18 21])
    warning(['Matched-pair counts differ from Phase-2 reference [13 9 18 21]. ' ...
             'Check local ESA September files and discharge.mat before accepting the figure.']);
end
writetable(PAIR,fullfile(OUT,'Figure3_matched_pairs.csv'));
annual=table();
for s=1:4
    annual=[annual;table(repmat(string(SYSTEMS{s}),NY,1),YEARS,Q(:,s), ...
        ANOM(:,s),VALID_PIX(:,s),'VariableNames', ...
        {'System','Year','MayAugQ_km3','SepSSSAnomaly_PSU','SepValidPixels'})]; %#ok<AGROW>
end
writetable(annual,fullfile(OUT,'Figure3_annual_Q_SSS.csv'));
allMedian=median(PAIR.AbsSSSDiff_PSU);
fprintf('Matched year pairs: %d; pooled median |Delta Sep SSS| = %.2f PSU (non-independent pairs)\n', ...
    height(PAIR),allMedian);

%% --- 5. Figure layout --------------------------------------------------
% Final-size layout: 18 cm wide; Arial throughout; vector PDF and 600 dpi PNG.
fig=figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[2 2 18.0 12.6]);
axA=axes('Parent',fig,'Position',[.075 .555 .265 .345]);
axB=axes('Parent',fig,'Position',[.425 .515 .465 .395]);
axC=axes('Parent',fig,'Position',[.095 .215 .810 .255]);

% (a) River freshwater input (case pair)
hold(axA,'on');
h=bar(axA,1:2,qc,0.55,'FaceColor','flat','EdgeColor','none');
h.CData=[COL(1,:);COL(2,:)];
set(axA,'XTick',1:2,'XTickLabel',string(CASE_YEARS), ...
    'FontName','Arial','FontSize',8.2,'TickDir','out','Box','off');
xlim(axA,[.45 2.55]);ylim(axA,[0 1.28*max(qc)]);
ylabel(axA,'May–August river input (km^3)','FontName','Arial','FontSize',8.2);
for k=1:2
    text(axA,k,qc(k)+max(qc)*.028,sprintf('%.1f',qc(k)), ...
         'FontName','Arial','FontSize',8.2,'FontWeight','bold', ...
         'HorizontalAlignment','center','Color',C.ink);
end
text(axA,.50,0.90,sprintf('Difference: %.2f %%',qDiffPct), ...
    'Units','normalized','HorizontalAlignment','center', ...
    'FontName','Arial','FontSize',8.0,'Color',C.muted);
styleCleanAxes(axA);

% (b) Geo-referenced common-pixel September SSS difference
axes(axB);hold(axB,'on');
m_proj('stereographic','lat',72,'long',160,'radius',20);
set(axB,'Color',C.ocean);
m_coast('patch',C.land,'edgecolor',C.coast,'linewidth',.6);
[xx,yy]=m_ll2xy(mapLon,mapLat);
valid=isfinite(xx)&isfinite(yy)&isfinite(mapDelta);
assert(nnz(valid)>=MIN_PIX,'Map projected pixels missing');
scatter(axB,xx(valid),yy(valid),23,mapDelta(valid),'s','filled', ...
    'MarkerEdgeColor','none');
L=max(.5,ceil(max(abs(mapDelta(valid)))*2)/2);
colormap(axB,divergingBlueRed(257));caxis(axB,[-L L]);

% Tight extent around marine pixels, mouth and sea name, correctly shaped.
[mx,my]=m_ll2xy(160,70);[sx,sy]=m_ll2xy(161,75.5);
[bx,by]=m_ll2xy(151,67.8);
xt=[xx(valid);mx;sx;bx];yt=[yy(valid);my;sy;by];
xt=xt(isfinite(xt));yt=yt(isfinite(yt));
cx=(min(xt)+max(xt))/2;cy=(min(yt)+max(yt))/2;
dx=max(diff([min(xt),max(xt)])*1.23,1e-3);
dy=max(diff([min(yt),max(yt)])*1.28,1e-3);
pa=(axB.Position(3)*fig.Position(3))/(axB.Position(4)*fig.Position(4));
if dx/dy<pa,dx=dy*pa;else,dy=dx/pa;end
xlim(axB,cx+[-.5 .5]*dx);ylim(axB,cy+[-.5 .5]*dy);
if isfile(BASIN)
  k=load(BASIN,'kolyma');
  if isfield(k,'kolyma')&&size(k.kolyma,1)==2
     m_plot(k.kolyma(1,:),k.kolyma(2,:),'Color',[.68 .52 .42],'LineWidth',.65);
  end
end
m_coast('line','color',C.coast,'linewidth',.50);
m_plot(160,70,'^','MarkerSize',5.5,'MarkerFaceColor',[.78 .30 .23], ...
    'MarkerEdgeColor','w');
m_text(161,75.5,'East Siberian Sea','FontName','Arial','FontSize',8.5, ...
    'FontAngle','italic','Color',[.19 .32 .43], ...
    'HorizontalAlignment','center');
m_text(151,67.8,'Kolyma Basin','FontName','Arial','FontSize',8.0, ...
    'FontWeight','bold','Color',C.ink,'HorizontalAlignment','center');
m_text(162.0,69.4,'Kolyma mouth','FontName','Arial','FontSize',7.6, ...
    'Color',C.ink,'HorizontalAlignment','left');
set(axB,'XTick',[],'YTick',[],'Box','on', ...
    'XColor',[.75 .80 .83],'YColor',[.75 .80 .83],'LineWidth',.65);
pb=axB.Position;cb=colorbar(axB,'eastoutside');axB.Position=pb;
cb.Units='normalized';cb.Position=[.910 .565 .014 .265];
cb.FontName='Arial';cb.FontSize=7.8;
cb.Label.String='September SSS: 2022 − 2019 (PSU)';
cb.Label.FontName='Arial';cb.Label.FontSize=8.0;

% (c) 4-system distributions for all volume-matched year pairs
hold(axC,'on');
maxVal=max(PAIR.AbsSSSDiff_PSU);cap=maxVal*1.16;
counts=zeros(1,4);
MARKERS={'o','s','^','d'};
for s=1:4
    sel=(PAIR.SystemIndex==s);v=PAIR.AbsSSSDiff_PSU(sel);
    counts(s)=numel(v);
    if isempty(v),continue;end
    jitter=.09*sin((1:numel(v))'*2.47);
    scatter(axC,s+jitter,v,25,MARKERS{s}, ...
        'MarkerFaceColor',COL(s,:),'MarkerEdgeColor','w', ...
        'LineWidth',.40,'MarkerFaceAlpha',.82);
    med=median(v);
    plot(axC,s+[-.20 .20],med+[0 0],'-','Color',C.ink,'LineWidth',2);
    text(axC,s,cap*.94,sprintf('n=%d',counts(s)), ...
        'HorizontalAlignment','center','FontName','Arial', ...
        'FontSize',7.8,'Color',C.muted);
end
% Highlight the focal Kolyma matched pair in the distributions.
cs=PAIR.SystemIndex==2&PAIR.YearA==2019&PAIR.YearB==2022;
if any(cs)
    v=PAIR.AbsSSSDiff_PSU(cs);
    scatter(axC,2,v,75,'o','MarkerEdgeColor',C.ink, ...
        'MarkerFaceColor','none','LineWidth',1.0);
end
set(axC,'XTick',1:4,'XTickLabel',SHORT,'FontName','Arial', ...
    'FontSize',7.8,'XLim',[.55 4.45], 'YLim',[0 cap*1.18]);
plot(axC,[3.62 3.8],[cap*1.1 cap*1.1],'-','Color',C.ink, ...
    'LineWidth',1.8,'HandleVisibility','off');
text(axC,3.83,cap*1.1,'Group median','FontName','Arial', ...
    'FontSize',7.4,'Color',C.ink,'VerticalAlignment','middle');
ylabel(axC,'|\DeltaSSS| (PSU)','Interpreter','tex', ...
    'FontName','Arial','FontSize',8.2);
styleCleanAxes(axC);
yline(axC,0,':','Color',[.71 .75 .78],'HandleVisibility','off');

% Consistent panel letters at upper-left.
text(axA,0,1.035,'(a)','Units','normalized','Clipping','off', ...
    'FontName','Arial','FontSize',10,'FontWeight','bold');
text(axB,0,1.035,'(b)','Units','normalized','Clipping','off', ...
    'FontName','Arial','FontSize',10,'FontWeight','bold');
text(axC,0,1.035,'(c)','Units','normalized','Clipping','off', ...
    'FontName','Arial','FontSize',10,'FontWeight','bold');

%% --- 6. Exports: write updated data version to Figure3_updated --------
drawnow;
exportgraphics(fig,fullfile(OUT,'Figure3_ContrastingShelfSSS.png'), ...
    'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,fullfile(OUT,'Figure3_ContrastingShelfSSS.pdf'), ...
    'ContentType','vector','BackgroundColor','white');
savefig(fig,fullfile(OUT,'Figure3_ContrastingShelfSSS.fig'));
F=fullfile(OUT,'Figure3_statistics.txt');
fid=fopen(F,'w');
[~,sourceName,sourceExt]=fileparts(RIVER);
 fprintf(fid,'River source: %s%s\n',sourceName,sourceExt);
fprintf(fid,'River aggregation: finite non-negative daily Q; complete calendar months only; no imputation/rescaling.\n');
fprintf(fid,'Kolyma years: 2019, 2022\nMay-Aug river Q: %.7f and %.7f km3\nRelative Q difference (mean denominator): %.4f %%\n',qc(1),qc(2),qDiffPct);
fprintf(fid,'ESA SSS pairwise common pixels: %d\nMean SSS delta 2022-2019: %.5f PSU\n',nnz(COMMON),caseMeanDelta);
fprintf(fid,'Total input-matched pairs: %d (dependent pairs)\nMedian |SSS difference|: %.5f PSU\n',height(PAIR),allMedian);
fprintf(fid,'Panel (c): n is number of matched year pairs, not number of independent years.\n');
fprintf(fid,'Panel (c): horizontal dark bars indicate group medians.\n');
fclose(fid);

% Caption is stored separately; Copernicus captions belong in the manuscript,
% not embedded in the figure artwork.
captionFile=fullfile(OUT,'Figure3_caption.txt');
fid=fopen(captionFile,'w');
fprintf(fid,['Figure 3. September SSS differences under comparable seasonal ' ...
    'river discharge. (a) May–August river input in the Kolyma system in ' ...
    '2019 and 2022; (b) September SSS difference (2022 minus 2019) over ' ...
    'common valid satellite pixels; and (c) absolute September SSS ' ...
    'differences for matched year pairs across the four river–shelf systems. ' ...
    'The red triangle marks the Kolyma mouth, horizontal bars indicate group ' ...
    'medians, and the open circle highlights the 2019–2022 Kolyma pair. ' ...
    'Sample sizes in (c) denote matched year pairs, which may share years.\n']);
fclose(fid);
fprintf('Figure 3 and reproducibility tables saved: %s\n',OUT);

%% --- Local helper functions --------------------------------------------
function G=readSeptemberOriginal(folder,years,mlon,mlat,radius)
    sample=dir(fullfile(folder,'2010','*-20100915-fv5.5.nc'));
    assert(numel(sample)==1,'ESA CCI v5.5 Sep 2010 sample missing/ambiguous');
    f=fullfile(sample(1).folder,sample(1).name);
    lon=double(ncread(f,'lon'));lat=double(ncread(f,'lat'));
    assert(isequal(size(lon),size(lat)),'ESA latitude/longitude mismatch');
    [nx,ny]=size(lon);
    ROI=false(nx,ny,4);
    for s=1:3,ROI(:,:,s)=geoRadius(lon,lat,mlon(s),mlat(s),radius);end
    ROI(:,:,4)=geoRadius(lon,lat,mlon(4),mlat(4),radius) | ...
               geoRadius(lon,lat,mlon(5),mlat(5),radius);
    ids=find(any(ROI,3)&isfinite(lon)&isfinite(lat));
    G.lon=lon(ids);G.lat=lat(ids);G.roi=false(numel(ids),4);
    for s=1:4,mask=ROI(:,:,s);G.roi(:,s)=mask(ids);end
    G.sss=nan(numel(ids),numel(years),'single');
    for iy=1:numel(years)
        yr=years(iy);
        ff=dir(fullfile(folder,sprintf('%04d',yr), ...
            sprintf('*-%04d0915-fv5.5.nc',yr)));
        if numel(ff)~=1
           warning('ESA CCI Sep %04d missing/ambiguous',yr);continue;
        end
        fn=fullfile(ff(1).folder,ff(1).name);
        t=double(ncread(fn,'time'));
        dt=datetime(1970,1,1)+days(t(1));
        assert(year(dt)==yr&&month(dt)==9,'ESA time mismatch in %s',fn);
        z=reshape(double(ncread(fn,'sss')),nx,ny);
        q1=reshape(ncread(fn,'sss_qc'),nx,ny);
        q2=reshape(ncread(fn,'isc_qc'),nx,ny);
        q3=reshape(ncread(fn,'lsc_qc'),nx,ny);
        ok=isfinite(z)&z>=0&z<=45&q1==0&q2==0&q3==0;
        vals=z(ids);vals(~ok(ids))=NaN;
        G.sss(:,iy)=single(vals);
        fprintf('ESA CCI September %d: %d valid pixels\n',yr,nnz(isfinite(vals)));
    end
end
function ok=geoRadius(lon,lat,lon0,lat0,radiusKm)
    dl=mod(lon-lon0+180,360)-180;
    a=sind((lat-lat0)/2).^2+cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    ok=2*6371*asin(sqrt(max(0,min(1,a))))<=radiusKm;
end
function cm=divergingBlueRed(n)
    cm=interp1([1 (n+1)/2 n], ...
       [[53 106 155];[250 250 247];[188 97 77]]/255,(1:n)');
end
function styleCleanAxes(ax)
    set(ax,'FontName','Arial','FontSize',8.0,'LineWidth',.75, ...
        'TickDir','out','Box','off','GridAlpha',.12);
    grid(ax,'on');
end
