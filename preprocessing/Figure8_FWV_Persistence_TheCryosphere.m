%% ========================================================================
% FIGURE 8 | TEMPORAL PERSISTENCE OF SHELF FRESHWATER STATE
% Main-text Figure 8 retains the original single-panel four-system line plot.
% The plotted series are April-to-later-month FWV correlations after removing
% the linear year trend from both annual series.
% Raw correlations are retained in diagnostic CSVs and discussed in text,
% but are not overlaid on the main figure.
% Significance stars use BH-FDR-adjusted p values for the 20 detrended tests.
%
% Outputs audit-ready monthly/yearly records. An OPTIONAL extra analysis
% computes an approximate freshwater transport across the 450-km RADIAL
% perimeter when the original NetCDF truly provides compatible 3D native
% grid velocity. This transport is NOT a closed freshwater budget, and
% is NOT a tagged river freshwater tracer.
%
% IMPORTANT: enable flux ONLY after confirming vxo/vyo and so share the
% same physical cell-center grid (matching dimensions alone is insufficient).
%
% Required: base MATLAB + NetCDF, original TOPAZ4 and ArcticGRO MAT.
% No M_Map or Statistics Toolbox required. Tested by static review only.
%% ========================================================================
clear; clc; close all;

%% 0. USER PATHS AND FIXED DEFINITIONS
cfg = openresearch_config();
OUT = fullfile(cfg.processedOutputRoot,'Figure8');
if ~isfolder(OUT), mkdir(OUT); end
TOPAZ = cfg.topazDir;
RIVER = cfg.dailyDischargeMat;
assert(isfolder(TOPAZ),'TOPAZ4 directory not found: %s',TOPAZ);
assert(isfile(RIVER),'Unified daily discharge.mat not found: %s',RIVER);

YEARS = (2010:2023)'; NY=numel(YEARS);
MONTHS=4:9; NM=numel(MONTHS); NT=NY*NM; NS=4;
SYSTEMS={'Mackenzie-Beaufort','Kolyma-East Siberian', ...
         'Lena-Laptev','Ob-Yenisei-Kara'};
SHORT={'Mackenzie–Beaufort','Kolyma–East Siberian','Lena–Laptev','Ob–Yenisei–Kara'};
GROUPS={1,3,4,[5 6]};
MOUTH_LON={-136.5,160,130,[80 70]};
MOUTH_LAT={69.5,70,72,[73 73]};
RADIUS_KM=450; BATH_MIN=5; BATH_MAX=200;
ZMAX=50; SREF=34.8; MIN_FIXED_CELLS=30;
COLORS=[48 107 149;200 113 76;100 150 135;151 128 171]/255;
BLUE=COLORS(1,:); ORANGE=COLORS(2,:);
CASE_YEARS=[2019 2022]; KOLYMA_SYSTEM=2;

% Optional physical transport diagnostic: OFF until the user has verified
% that vxo/vyo are genuinely co-located with salinity in the source product.
% If enabled, 3D velocity dimensions/grid names are checked and the run
% stops instead of inventing a flux when those tests fail.
CALCULATE_OUTER_3D_FLUX=false;
FLUX_MIN_VALID_BOUNDARY_FRACTION=0.80;

%% 1. UNIFIED DAILY ARCTICGRO INPUT AND MONTHLY ADAPTER
% Phase-2 audited primary policy:
% finite nonnegative daily observations are retained; A/P/blank flags are
% provenance only. Missing days are not interpolated and incomplete months
% are not rescaled. Every May-August month must have 100% valid daily coverage.
% Monthly volume = sum(Q_daily [m3/s]) * 86400 / 1e9, in km3.

D=load(RIVER,'date','discharge','river_names');
assert(all(isfield(D,{'date','discharge','river_names'})), ...
    'Unified discharge.mat must contain date, discharge and river_names.');
if isdatetime(D.date)
    dateDaily=D.date(:);
else
    dateDaily=datetime(double(D.date(:)),'ConvertFrom','datenum');
end
Qdaily=double(D.discharge);
assert(size(Qdaily,1)==numel(dateDaily)&&size(Qdaily,2)==6, ...
    'Unexpected discharge dimensions; expected [daily records x 6 rivers].');
assert(all(~isnat(dateDaily)),'Daily date vector contains invalid dates.');
assert(all(diff(dateDaily)>days(0)), ...
    'Daily dates are not strictly increasing or contain duplicates.');
if any(diff(dateDaily)~=days(1))
    warning(['Daily date sequence contains gaps. Monthly coverage will identify ' ...
        'incomplete months; no missing observations will be imputed or rescaled.']);
end
expected=["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"];
assert(isequal(lower(strip(string(D.river_names(:)))),lower(expected)), ...
    'Unexpected river ordering in discharge.mat.');

MONTHLY_VOLUME_KM3=nan(NY,12,6);
MONTHLY_COVERAGE=nan(NY,12,6);
for yi=1:NY
    yy=YEARS(yi);
    for mo=1:12
        inMonth=year(dateDaily)==yy & month(dateDaily)==mo;
        nCalendar=eomday(yy,mo);
        for rr=1:6
            valid=inMonth & isfinite(Qdaily(:,rr)) & Qdaily(:,rr)>=0;
            MONTHLY_COVERAGE(yi,mo,rr)=nnz(valid)/nCalendar;
            MONTHLY_VOLUME_KM3(yi,mo,rr)=sum(Qdaily(valid,rr))*86400/1e9;
        end
    end
end

Q_MONTH=nan(NY,4,NS);
Q_CUM=nan(NY,6,NS); % April, May, June, July, August, September
Q_TOTAL=nan(NY,NS);
TIMING=nan(NY,NS);
for s=1:NS
    for yi=1:NY
        rawQ=reshape(double(MONTHLY_VOLUME_KM3(yi,5:8,GROUPS{s})),4,[]);
        cover=reshape(double(MONTHLY_COVERAGE(yi,5:8,GROUPS{s})),4,[]);
        if ~all(isfinite(rawQ(:))) || ~all(rawQ(:)>=0) || ...
           ~all(isfinite(cover(:))) || ~all(cover(:)>=1-1e-12)
            continue;
        end
        monthly=sum(rawQ,2); % Kara = Yenisei + Ob, month by month.
        total=sum(monthly);
        if total<=0,continue;end
        Q_MONTH(yi,:,s)=monthly(:)';
        Q_TOTAL(yi,s)=total;
        Q_CUM(yi,:,s)=[0 cumsum(monthly)' total];
        TIMING(yi,s)=sum((1:4)'.*(monthly/total));
    end
end

i2019=find(YEARS==2019,1);i2022=find(YEARS==2022,1);
assert(~isempty(i2019)&&~isempty(i2022)&& ...
    all(isfinite(Q_TOTAL([i2019 i2022],2))), ...
    'Kolyma 2019/2022 discharge totals are unavailable.');
kq=Q_TOTAL([i2019 i2022],2);
fprintf('Unified discharge.mat: Kolyma 2019=%.7f km3; 2022=%.7f km3; difference=%.4f%%\n', ...
    kq(1),kq(2),100*abs(diff(kq))/mean(kq));

%% 2. NATIVE TOPAZ4 GRID AND ORIGINAL VARIABLES INVENTORY
f0=locateTOPAZ(TOPAZ,2010,4);
lonAll=double(ncread(f0,'longitude'));
latAll=double(ncread(f0,'latitude'));
bathAll=double(ncread(f0,'model_depth'));
xAll=double(ncread(f0,'x')); yAll=double(ncread(f0,'y'));
zAll=double(ncread(f0,'depth')); zAll=zAll(:);
assert(isequal(size(lonAll),size(latAll),size(bathAll)) && ...
       isequal(size(lonAll),[numel(xAll) numel(yAll)]), ...
       'TOPAZ4 geographic/native grid dimensions mismatch.');
nz=find(zAll>=ZMAX,1,'first');
assert(~isempty(nz) && nz>=2 && abs(zAll(1))<1e-6, ...
    'Original TOPAZ4 depth must start at 0 and extend to 50 m.');
Z=zAll(1:nz);
dxKm=abs(median(diff(xAll)))*100; % native x,y units: 100 km

dyKm=abs(median(diff(yAll)))*100;
assert(dxKm>0 && dyKm>0 && dxKm<100 && dyKm<100, ...
    'Unexpected TOPAZ native-grid spacing. Check x/y units before analysis.');
AREA_ALL=dxKm*dyKm*((1+sind(latAll))/2).^2; % km^2
writeVelocityInventory(f0,fullfile(OUT,'TOPAZ_velocity_preflight.txt'));
HAS_CURRENTS=true;
try
 ncinfo(f0,'vxo');ncinfo(f0,'vyo');
catch ME
 HAS_CURRENTS=false;
 warning('Original TOPAZ4 velocity variables unavailable; skip panel (d): %s',ME.message);
end

% Optional flux must pass variable-shape and named-dimension tests.
if CALCULATE_OUTER_3D_FLUX
 assert(HAS_CURRENTS,'Cannot enable 3D flux without vxo/vyo.');
 checkFluxCompatibility(f0,lonAll,nz);
 fprintf('OPTIONAL 3D outer-radius transport ENABLED; verify grid staggering.\n');
else
 fprintf('3D boundary transport DISABLED pending velocity-grid verification.\n');
end

%% 3. STATIC SHELF DOMAIN AND 84-MONTH NATIVE-GRID DATA
REG=struct([]);
for s=1:NS
 d0=inf(size(lonAll)); nearest=ones(size(lonAll));
 for j=1:numel(MOUTH_LON{s})
  dd=greatCircleKm(lonAll,latAll,MOUTH_LON{s}(j),MOUTH_LAT{s}(j));
  take=dd<d0; d0(take)=dd(take);nearest(take)=j;
 end
 eligible=isfinite(bathAll)&bathAll>=BATH_MIN&bathAll<=BATH_MAX & ...
          isfinite(lonAll)&isfinite(latAll);
 inside=eligible & d0<=RADIUS_KM;
 [ii,jj]=find(inside);
 assert(~isempty(ii),'No eligible marine cells for %s.',SYSTEMS{s});
 ix=max(1,min(ii)-2):min(size(inside,1),max(ii)+2);
 iy=max(1,min(jj)-2):min(size(inside,2),max(jj)+2);
 REG(s).ix=ix;REG(s).iy=iy;
 REG(s).inside=inside(ix,iy);REG(s).eligible=eligible(ix,iy);
 REG(s).distance=d0(ix,iy);REG(s).nearest=nearest(ix,iy);
 REG(s).lon=lonAll(ix,iy);REG(s).lat=latAll(ix,iy);
 REG(s).bottomDepth=min(bathAll(ix,iy),ZMAX);
 REG(s).area=AREA_ALL(ix,iy);
 REG(s).ids=find(REG(s).inside); np=numel(REG(s).ids);
 REG(s).FWC_A=nan(np,NT,'single'); % constant-bottom comparison
 REG(s).FWC_C=nan(np,NT,'single'); % Phase-3 primary local-linear bottom closure
 REG(s).UR=nan(np,NT,'single');
 REG(s).SHELF_CELLS=np;
 [ex,nxhat,ey,nyhat]=nativeUnitVectors(REG(s).lon,REG(s).lat);
 REG(s).ex=ex;REG(s).nxhat=nxhat;
 REG(s).ey=ey;REG(s).nyhat=nyhat;
 re=nan(size(REG(s).lon));rn=re;
 for j=1:numel(MOUTH_LON{s})
  [e,n]=outwardRadialUnit(REG(s).lon,REG(s).lat, ...
                       MOUTH_LON{s}(j),MOUTH_LAT{s}(j));
  cells=REG(s).nearest==j;
  re(cells)=e(cells);rn(cells)=n(cells);
 end
 REG(s).re=re;REG(s).rn=rn;
 if CALCULATE_OUTER_3D_FLUX
  REG(s).face=buildOuterFaces(REG(s),dxKm,dyKm);
 else
  REG(s).face=[];
 end
 fprintf('%-26s: static candidate shelf cells: %d\n',SYSTEMS{s},np);
end

% Transport table stored separately because this is only the radial segment
% of the boundary, excluding coastline and bathymetric-mask intersections.
FLUX_ROWS=cell(0,8);
for yi=1:NY
 for mi=1:NM
  yr=YEARS(yi);mo=MONTHS(mi); t=(yi-1)*NM+mi;
  fn=locateTOPAZ(TOPAZ,yr,mo);
  for s=1:NS
   R=REG(s);ix=R.ix;iy=R.iy;
   sal=readNativeCube(fn,'so',ix,iy,nz);
   fwA=integrateFWCConstantBottom(sal,Z,R.bottomDepth,R.inside,SREF);
   fwC=integrateFWCLinearBottom(sal,Z,R.bottomDepth,R.inside,SREF);
   REG(s).FWC_A(:,t)=single(fwA(R.ids));
   REG(s).FWC_C(:,t)=single(fwC(R.ids));
   if HAS_CURRENTS && mo>=5 && mo<=8
    [u0,v0]=readSurfaceVelocity(fn,ix,iy);
    ok=isfinite(u0)&isfinite(v0)&abs(u0)<5&abs(v0)<5 & ...
       isfinite(fwC)&R.inside;
    uE=u0.*R.ex+v0.*R.ey;
    vN=u0.*R.nxhat+v0.*R.nyhat;
    ur=uE.*R.re+vN.*R.rn;
    ur(~ok)=NaN;
    REG(s).UR(:,t)=single(ur(R.ids));
    if CALCULATE_OUTER_3D_FLUX
     % Deliberately require full-depth velocities and co-location metadata.
     uu=readNativeCube(fn,'vxo',ix,iy,nz);
     vv=readNativeCube(fn,'vyo',ix,iy,nz);
     [fRate,cov,nFaces,nGood]=boundaryFreshwaterTransport( ...
          sal,uu,vv,Z,R.bottomDepth,R.face,SREF);
     if cov<FLUX_MIN_VALID_BOUNDARY_FRACTION, fRate=NaN; end
     nDays=eomday(yr,mo);
     fwKm3= fRate*(nDays*86400)/1e9;
     FLUX_ROWS(end+1,:)={string(SYSTEMS{s}),yr,mo, ...
         fRate,fwKm3,cov,nFaces,nGood}; %#ok<SAGROW>
    end
   end
  end
 end
 fprintf('TOPAZ4 original %d complete (%d/%d)\n',YEARS(yi),yi,NY);
end

%% 4. STRICT JOINT COMMON FOOTPRINT, FWV AND SURFACE-RADIAL CONTEXT
FWV=nan(NY,NM,NS); UR=nan(NY,NM,NS);
FIXED_N=zeros(NS,1); FIXED_AREA=zeros(NS,1);
for s=1:NS
 R=REG(s);
 FA=double(R.FWC_A);
 F=double(R.FWC_C); % Phase-3 primary local-linear bottom closure
 V=double(R.UR);
 stable=all(isfinite(FA),2)&all(isfinite(F),2); % joint 84-month mask
 FIXED_N(s)=nnz(stable);
 assert(FIXED_N(s)>=MIN_FIXED_CELLS, ...
       'Too few joint-valid cells in ALL 84 months: %s',SYSTEMS{s});
 a0=R.area(R.ids); a=a0(stable);
 FIXED_AREA(s)=sum(a);
 for yi=1:NY
  for mi=1:NM
   t=(yi-1)*NM+mi;
   f=F(stable,t);
   FWV(yi,mi,s)=sum(f.*a)/1000;
   v=V(stable,t);
   good=isfinite(v);
   if any(good) && sum(a(good))/sum(a)>=.85
    UR(yi,mi,s)=sum(v(good).*a(good))/sum(a(good));
   end
  end
 end
 fprintf('%s: 84-month joint cells=%d, area=%.0f km2\n', ...
         SYSTEMS{s},FIXED_N(s),FIXED_AREA(s));
end

expectedFixed=[489;1438;1241;2448];
assert(isequal(FIXED_N,expectedFixed), ...
    ['Figure 8 TOPAZ joint-mask counts differ from the Phase-2/Phase-3 audit. ' ...
     'Check TOPAZ files and vertical-closure validity rules.']);

%% 5. PERSISTENCE, RIVER INPUT--STORAGE ADJUSTMENT, AND Q CORRELATIONS
% Persistence is between YEARS (n<=14), not between grid cells.
PERSIST=table(); YEARLY=table(); MONTHLY=table();
TIMING_TEST=table();
for s=1:NS
 April=FWV(:,1,s);
 for mi=2:NM
  im=mi-1; % May through September
  later=FWV(:,mi,s);
  qt=Q_CUM(:,mi,s); % May,Jun,Jul,Aug,Sep
  [rRaw,pRaw,nRaw]=pearsonNoToolbox(April,later);
  [rQ,pQ,nQ]=partialPearson(April,later,qt);
  % Detrended correlation is the partial correlation controlling linear year.
  [rDet,pDet,nDet]=partialPearson(April,later,double(YEARS));
  PERSIST=[PERSIST;table(string(SYSTEMS{s}),MONTHS(mi),nRaw, ...
       rRaw,pRaw,rDet,pDet,nDet,rQ,pQ,nQ, ...
       'VariableNames',{'System','Month','N','R_AprFWV_Raw','P_Raw', ...
       'R_AprFWV_Detrended','P_Detrended','N_Detrended', ...
       'R_controlCumRiverQ','P_controlCumRiverQ','N_controlQ'})]; %#ok<AGROW>
 end
 delta=FWV(:,end,s)-FWV(:,1,s);
 [rQ,pQ,nQ]=pearsonNoToolbox(Q_TOTAL(:,s),delta);
 [rT,pT,nT]=pearsonNoToolbox(TIMING(:,s),delta);
 [rTP,pTP,nTP]=partialPearson(TIMING(:,s),delta,Q_TOTAL(:,s));
 TIMING_TEST=[TIMING_TEST;table(string(SYSTEMS{s}),nT,rT,pT, ...
     rTP,pTP,nTP,'VariableNames',{'System','N','R_Timing_DeltaFWV', ...
     'P_Timing_DeltaFWV','PartialR_Timing_DeltaFWV_controlQ', ...
     'PartialP_controlQ','N_partialQ'})]; %#ok<AGROW>
 YEARLY=[YEARLY;table(repmat(string(SYSTEMS{s}),NY,1),YEARS, ...
   Q_TOTAL(:,s),TIMING(:,s),FWV(:,1,s),FWV(:,end,s),delta, ...
   repmat(rQ,NY,1),repmat(pQ,NY,1),repmat(nQ,NY,1), ...
   'VariableNames',{'System','Year','MayAugRiverQ_km3','TimingCentroid_MonthIndex', ...
   'AprilFWV_km3', ...
   'SeptemberFWV_km3','SeasonalDeltaFWV_km3', ...
   'R_Q_vs_DeltaFWV','P_Q_vs_DeltaFWV','N_Q_vs_DeltaFWV'})]; %#ok<AGROW>
 for yi=1:NY
  for mi=1:NM
   riverCumulative=Q_CUM(yi,mi,s);
   if mi==1,riverMonthly=0;
   elseif mi<=5,riverMonthly=Q_MONTH(yi,mi-1,s);
   else,riverMonthly=0;end
   MONTHLY=[MONTHLY;table(string(SYSTEMS{s}),YEARS(yi),MONTHS(mi), ...
        FWV(yi,mi,s),FWV(yi,mi,s)-FWV(yi,1,s), ...
        riverCumulative,riverMonthly,UR(yi,mi,s), ...
        'VariableNames',{'System','Year','Month','FWV_km3', ...
        'DeltaFWV_fromApril_km3','CumulativeRiverQ_sinceMay_km3', ...
        'MonthlyRiverQ_km3','MeanSurfaceRadialCurrent_mps'})]; %#ok<AGROW>
  end
 end
end

% BH-FDR is calculated separately for raw and detrended 20-test families.
% Main Figure 8 displays only the detrended series.
PERSIST.P_FDR_BH_Raw = bhAdjust(PERSIST.P_Raw);
PERSIST.P_FDR_BH_Detrended = bhAdjust(PERSIST.P_Detrended);
PERSIST.Significant_FDR05_Detrended = PERSIST.P_FDR_BH_Detrended < 0.05;

writetable(PERSIST,fullfile(OUT,'Figure8_FWV_persistence.csv'));
writetable(TIMING_TEST,fullfile(OUT,'Figure8_timing_vs_seasonal_FWV.csv'));
writetable(YEARLY,fullfile(OUT,'Figure8_river_and_storage_annual.csv'));
writetable(MONTHLY,fullfile(OUT,'Figure8_river_FWV_current_monthly.csv'));
writetable(table(string(SYSTEMS(:)),FIXED_N,FIXED_AREA, ...
 'VariableNames',{'System','StableCells84','FixedArea_km2'}), ...
 fullfile(OUT,'Figure8_common_footprint_QC.csv'));
if CALCULATE_OUTER_3D_FLUX
 FTable=cell2table(FLUX_ROWS,'VariableNames', ...
  {'System','Year','Month','OuterFreshwaterFlux_m3ps', ...
   'OuterFreshwaterEquivalent_km3','ValidBoundaryLengthFraction', ...
   'TotalBoundaryFaces','ValidBoundaryFaces'});
 writetable(FTable,fullfile(OUT,'Optional_450km_outer_flux.csv'));
end

%% 6. THE CRYOSPHERE-STYLE MAIN-TEXT FIGURE 8: TEMPORAL PERSISTENCE
% All data processing, correlations, and BH-FDR calculations above are unchanged.
% Single-panel figure: no panel letter is used.
fig=figure('Color','w','Renderer','painters', ...
    'Units','centimeters','Position',[2 2 17.8 9.6],'InvertHardcopy','off');
INK=[41 52 61]/255;
axA=axes('Parent',fig,'Position',[.105 .17 .855 .675]);
set(axA,'FontName','Arial','FontSize',8.4,'LineWidth',.75, ...
    'XColor',INK,'YColor',INK,'Box','off','TickDir','out', ...
    'GridAlpha',.22,'GridColor',[.82 .85 .87],'Layer','top');
hold(axA,'on'); grid(axA,'on');

for s=1:NS
    rval=nan(1,5);
    for mm=5:9
        j=find(PERSIST.System==string(SYSTEMS{s}) & PERSIST.Month==mm);
        assert(numel(j)==1,'Persistence index mismatch for %s, month %d.',SYSTEMS{s},mm);
        rval(mm-4)=PERSIST.R_AprFWV_Detrended(j);
    end
    plot(axA,5:9,rval,'-','Color',COLORS(s,:), ...
        'LineWidth',1.45,'HandleVisibility','off');

    sigMonth=false(1,5);
    for mm=5:9
        j=find(PERSIST.System==string(SYSTEMS{s}) & PERSIST.Month==mm,1);
        sigMonth(mm-4)=~isempty(j) && PERSIST.P_FDR_BH_Detrended(j)<0.05;
    end
    for kk=1:5
        mm=kk+4;
        if ~isfinite(rval(kk)), continue; end
        if sigMonth(kk)
            plot(axA,mm,rval(kk),'*','Color',COLORS(s,:), ...
                'MarkerSize',8.5,'LineWidth',1.25,'HandleVisibility','off');
        else
            plot(axA,mm,rval(kk),'o','Color',COLORS(s,:), ...
                'MarkerFaceColor','w','MarkerSize',4.2, ...
                'LineWidth',1.35,'HandleVisibility','off');
        end
    end
    plot(axA,nan,nan,'-o','Color',COLORS(s,:), ...
        'MarkerFaceColor','w','LineWidth',1.45,'MarkerSize',4.2, ...
        'DisplayName',SHORT{s});
end

% Explain the significance symbol in the figure itself.
plot(axA,nan,nan,'*','Color',INK,'MarkerSize',8.5,'LineWidth',1.2, ...
    'DisplayName','q < 0.05 (BH-FDR)');

set(axA,'XTick',5:9,'XTickLabel',{'May','Jun','Jul','Aug','Sep'});
xlim(axA,[4.8 9.2]); ylim(axA,[-0.5 1.1]); yticks(axA,-1:.5:1);
xlabel(axA,'Month','FontName','Arial','FontSize',8.7,'Color',INK);
ylabel(axA,'Detrended April–later FWV correlation (r)', ...
    'FontName','Arial','FontSize',8.7,'Color',INK);
lgd=legend(axA,'Location','southwest','NumColumns',2,'Box','off', ...
    'FontName','Arial','FontSize',7.0);
lgd.Units='normalized';
% lgd.Position=[.085 .895 .84 .045];
% axA.Position=[.105 .17 .855 .675];

drawnow;
exportgraphics(fig,fullfile(OUT,'Figure8_FWV_Persistence.png'), ...
    'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,fullfile(OUT,'Figure8_FWV_Persistence.pdf'), ...
    'ContentType','vector','BackgroundColor','white');
savefig(fig,fullfile(OUT,'Figure8_FWV_Persistence.fig'));
fprintf('\nSaved main-text Figure 8: %s\n',OUT);

%% 7. WRITE INTERPRETATION AND LIMITS
fid=fopen(fullfile(OUT,'Figure8_README_LIMITATIONS.txt'),'w');
assert(fid>0,'Cannot write Figure 8a limitations file.');
fprintf(fid,[ ...
 'Figure 8 displays detrended April-to-later-month FWV correlations.\n' ...
 'Raw correlations are retained in Figure8_FWV_persistence.csv for comparison and reporting in the manuscript text.\n' ...
 'Detrending is implemented as partial correlation controlling linear year, equivalent to detrending both annual series.\n' ...
 'Significance stars indicate BH-FDR q < 0.05 across the 20 detrended system-month tests.\n' ...
 'Raw and detrended p/q values are exported separately.\n' ...
 'TOPAZ4B: 2010-2023 April-September; Phase-3 primary local-linear bottom closure.\n' ...
 'FWV uses Sref=34.8 and salinity integrated over 0-50 m.\n' ...
 'Spatial domain: within 450 km of river mouth(s), bottom depth 5-200 m.\n' ...
 'Only grid cells valid in all 84 months under both bottom closures are used.\n' ...
 'There are at most 14 annual samples; correlations describe statistical persistence, not causal retention.\n' ...
 'The analysis does not identify river-source water, transport pathways, or residence time.\n' ...
 'Daily river data: unified discharge.mat; finite nonnegative observations retained; no imputation/rescaling.\n']);
fclose(fid);

fid=fopen(fullfile(OUT,'Figure8_caption.txt'),'w');
assert(fid>0,'Cannot write Figure 8 caption.');
fprintf(fid,['Figure 8. Temporal persistence of shelf freshwater storage ' ...
 'across the four Arctic river–shelf systems. Lines show correlations ' ...
 'between April FWV and monthly FWV from May to September after removing ' ...
 'linear temporal trends from both annual series. Asterisks indicate ' ...
 'Benjamini–Hochberg false discovery rate (FDR)-adjusted significance ' ...
 '(q < 0.05) across the 20 system-by-month tests.\n']);
fclose(fid);

fprintf('Figure 8 calculations and figure saved in: %s\n',OUT);

%% =========================== LOCAL FUNCTIONS =============================
function fn=locateTOPAZ(folder,yr,mo)
 ff=dir(fullfile(folder,sprintf('%04d',yr), ...
          sprintf('*_%04d%02d15_*.nc',yr,mo)));
 assert(numel(ff)==1,'Missing/duplicate TOPAZ4 %04d-%02d',yr,mo);
 fn=fullfile(ff(1).folder,ff(1).name);
 tt=double(ncread(fn,'time'));
 dt=datetime(1950,1,1)+hours(tt(1));
 assert(year(dt)==yr && month(dt)==mo,'TOPAZ date mismatch: %s',fn);
end
function d=greatCircleKm(lon,lat,lon0,lat0)
 dl=mod(lon-lon0+180,360)-180;
 h=sind((lat-lat0)/2).^2+cosd(lat).*cosd(lat0).*sind(dl/2).^2;
 d=2*6371*asin(sqrt(max(0,min(1,h))));
end
function A=readNativeCube(fn,name,ix,iy,nz)
 A=double(ncread(fn,name,[ix(1) iy(1) 1 1], ...
         [numel(ix) numel(iy) nz 1]));
 A=reshape(A,numel(ix),numel(iy),nz);
 A(~isfinite(A)|abs(A)>1e10)=NaN;
end
function [u,v]=readSurfaceVelocity(fn,ix,iy)
 nx=numel(ix);ny=numel(iy);
 u=double(ncread(fn,'vxo',[ix(1) iy(1) 1 1],[nx ny 1 1]));
 v=double(ncread(fn,'vyo',[ix(1) iy(1) 1 1],[nx ny 1 1]));
 u=reshape(u,nx,ny);v=reshape(v,nx,ny);
 u(~isfinite(u)|abs(u)>1e10)=NaN;
 v(~isfinite(v)|abs(v)>1e10)=NaN;
end
function FWC=integrateFWCConstantBottom(S,Z,H,wet,Sref)
% Phase-2 comparison closure: trapezoids on complete fixed-Z intervals,
% with constant deepest freshwater fraction over the unresolved bottom tail.
 [nx,ny,nz]=size(S);FWC=zeros(nx,ny);
 valid=isfinite(S)&S>=0&S<=45;
 bad=wet&~valid(:,:,1);
 for k=1:nz-1
  dz=max(0,min(H,Z(k+1))-Z(k));
  active=wet&dz>1e-8;
  full=active&H>=Z(k+1)-1e-8;
  part=active&~full;
  a=S(:,:,k);b=S(:,:,k+1);
  va=valid(:,:,k);vb=valid(:,:,k+1);
  bad=bad|(full&~(va&vb))|(part&~va);
  good=full&va&vb;
  FWC(good)=FWC(good)+(1-(a(good)+b(good))/(2*Sref)).*dz(good);
  good=part&va;
  FWC(good)=FWC(good)+(1-a(good)/Sref).*dz(good);
 end
 FWC(~(wet&~bad&H>0))=NaN;
end

function FWC=integrateFWCLinearBottom(S,Z,H,wet,Sref)
% Phase-3 primary closure: trapezoids on complete intervals and local-linear
% salinity extrapolation over the unresolved partial-bottom interval.
 [nx,ny,nz]=size(S);FWC=zeros(nx,ny);
 valid=isfinite(S)&S>=0&S<=45;
 bad=wet&~valid(:,:,1);
 for k=1:nz-1
  full=wet&H>=Z(k+1)-1e-8;
  bad=bad|(full&~(valid(:,:,k)&valid(:,:,k+1)));
  good=full&valid(:,:,k)&valid(:,:,k+1);
  a=S(:,:,k);b=S(:,:,k+1);
  FWC(good)=FWC(good)+(1-(a(good)+b(good))/(2*Sref))*(Z(k+1)-Z(k));
 end
 tailMissing=false(nx,ny);tailOut=false(nx,ny);
 for k=2:nz-1
  tail=wet&H>Z(k)+1e-8&H<Z(k+1)-1e-8;
  have=valid(:,:,k-1)&valid(:,:,k);
  tailMissing=tailMissing|(tail&~have);
  delta=H-Z(k);
  prev=S(:,:,k-1);top=S(:,:,k);
  gradient=(top-prev)/(Z(k)-Z(k-1));
  sBottom=top+gradient.*delta;
  physical=isfinite(sBottom)&sBottom>=0&sBottom<=45;
  tailOut=tailOut|(tail&have&~physical);
  good=tail&have&physical;
  fTop=1-top/Sref;fBottom=1-sBottom/Sref;
  FWC(good)=FWC(good)+.5*(fTop(good)+fBottom(good)).*delta(good);
 end
 bad=bad|tailMissing|tailOut;
 FWC(~(wet&~bad&H>0))=NaN;
end

function [ex,nxhat,ey,nyhat]=nativeUnitVectors(lon,lat)
 [nx,ny]=size(lon);assert(nx>=3&&ny>=3,'TOPAZ grid crop too small');
 dxlon=mod(lon(2:end,:)-lon(1:end-1,:)+180,360)-180;
 dxlat=lat(2:end,:)-lat(1:end-1,:);
 xE=[cosd((lat(2:end,:)+lat(1:end-1,:))/2).*dxlon; ...
      cosd(lat(end,:)).*dxlon(end,:)];
 xN=[dxlat;dxlat(end,:)];
 dylon=mod(lon(:,2:end)-lon(:,1:end-1)+180,360)-180;
 dylat=lat(:,2:end)-lat(:,1:end-1);
 yE=[cosd((lat(:,2:end)+lat(:,1:end-1))/2).*dylon, ...
      cosd(lat(:,end)).*dylon(:,end)];
 yN=[dylat,dylat(:,end)];
 sx=hypot(xE,xN);sy=hypot(yE,yN);
 ex=xE./sx;nxhat=xN./sx;
 ey=yE./sy;nyhat=yN./sy;
end
function [east,north]=outwardRadialUnit(lon,lat,lon0,lat0)
 dl=mod(lon-lon0+180,360)-180;
 east=cosd(lat).*sind(dl);
 north=cosd(lat0).*sind(lat)-sind(lat0).*cosd(lat).*cosd(dl);
 r=hypot(east,north);
 east=east./r;north=north./r;
 east(r<1e-10)=NaN;north(r<1e-10)=NaN;
end
function q=bhAdjust(p)
% Benjamini-Hochberg FDR-adjusted p-values, returned in original order.
 p=double(p(:)); q=nan(size(p)); ok=isfinite(p);
 pv=p(ok); m=numel(pv); if m==0, return; end
 [ps,ord]=sort(pv);
 qs=ps.*m./(1:m)';
 for k=m-1:-1:1, qs(k)=min(qs(k),qs(k+1)); end
 qs=min(qs,1); temp=nan(m,1); temp(ord)=qs; q(ok)=temp;
end

function [r,p,n]=pearsonNoToolbox(x,y)
 x=double(x(:));y=double(y(:));
 ok=isfinite(x)&isfinite(y);n=nnz(ok);r=NaN;p=NaN;
 if n<5,return;end
 x=x(ok);y=y(ok);
 if std(x)<=1e-12||std(y)<=1e-12,return;end
 cc=corrcoef(x,y);r=cc(1,2);
 if abs(r)>=1,p=0;return;end
 tt=r*sqrt((n-2)/max(eps,1-r^2));
 p=betainc((n-2)/(n-2+tt^2),(n-2)/2,.5);
end
function [r,p,n]=partialPearson(x,y,z)
 x=double(x(:));y=double(y(:));z=double(z(:));
 ok=isfinite(x)&isfinite(y)&isfinite(z);
 n=nnz(ok);r=NaN;p=NaN;if n<6,return;end
 Z=[ones(n,1) z(ok)];
 xx=x(ok)-Z*(Z\x(ok));yy=y(ok)-Z*(Z\y(ok));
 if std(xx)<1e-12||std(yy)<1e-12,return;end
 cc=corrcoef(xx,yy);r=cc(1,2);
 if abs(r)>=1,p=0;return;end
 tt=r*sqrt((n-3)/max(eps,1-r^2));
 p=betainc((n-3)/(n-3+tt^2),(n-3)/2,.5);
end
function writeVelocityInventory(fn,out)
 f=fopen(out,'w');assert(f>0,'Cannot create NetCDF inventory');
 [~,sourceName,sourceExt]=fileparts(fn);
 fprintf(f,'Source: %s%s\n',sourceName,sourceExt);
 for nm={'so','vxo','vyo'}
  try
   info=ncinfo(fn,nm{1});
   fprintf(f,'\n%s size=[%s]\n',nm{1},num2str(info.Size));
   for j=1:numel(info.Dimensions)
     fprintf(f,' Dimension %s length=%d\n', ...
       info.Dimensions(j).Name,info.Dimensions(j).Length);
   end
   for j=1:numel(info.Attributes)
    key=info.Attributes(j).Name;
    if strcmpi(key,'units')||strcmpi(key,'standard_name')|| ...
       strcmpi(key,'long_name')||strcmpi(key,'grid')
       val=info.Attributes(j).Value;
       if isnumeric(val),val=num2str(val);end
       fprintf(f,' Attribute %s: %s\n',key,char(string(val)));
    end
   end
  catch ME
    fprintf(f,'\n%s unavailable: %s\n',nm{1},ME.message);
  end
 end
 fprintf(f,['\nWARNING: Even matching dimensions DO NOT prove collocation.\n' ...
   'Inspect product grid staggering/velocity directions before flux.\n']);
 fclose(f);
end
function checkFluxCompatibility(fn,lonAll,nz)
 so=ncinfo(fn,'so');u=ncinfo(fn,'vxo');v=ncinfo(fn,'vyo');
 grids={so,u,v};
 for j=1:3
  q=grids{j};
  assert(numel(q.Size)>=4 && q.Size(1)==size(lonAll,1) && ...
      q.Size(2)==size(lonAll,2) && q.Size(3)>=nz, ...
      'Original so/vxo/vyo dimensions not compatible for 3D transport.');
 end
 for j=1:3
  q=grids{j};
  for k=1:3
   assert(strcmpi(q.Dimensions(k).Name,so.Dimensions(k).Name), ...
     'Different variable spatial dimension names: do not assume collocation.');
  end
 end
end
function faces=buildOuterFaces(R,dxKm,dyKm)
 % Only edges crossing 450-km radius AND both sides within 5-200 m.
 inside=R.inside;
 outside=R.eligible & R.distance>450;
 fX=(inside(1:end-1,:)&outside(2:end,:)) | ...
    (outside(1:end-1,:)&inside(2:end,:));
 fY=(inside(:,1:end-1)&outside(:,2:end)) | ...
    (outside(:,1:end-1)&inside(:,2:end));
 [ix,jx]=find(fX);[iy,jy]=find(fY);
 signX=2*double(inside(sub2ind(size(inside),ix,jx)))-1;
 signY=2*double(inside(sub2ind(size(inside),iy,jy)))-1;
 latX=.5*(R.lat(sub2ind(size(inside),ix,jx))+ ...
          R.lat(sub2ind(size(inside),ix+1,jx)));
 latY=.5*(R.lat(sub2ind(size(inside),iy,jy))+ ...
          R.lat(sub2ind(size(inside),iy,jy+1)));
 fxLen=dyKm*1000*((1+sind(latX))/2); % metres
 fyLen=dxKm*1000*((1+sind(latY))/2);
 faces.x_i=ix;faces.x_j=jx;faces.x_sign=signX;faces.x_len=fxLen;
 faces.y_i=iy;faces.y_j=jy;faces.y_sign=signY;faces.y_len=fyLen;
 faces.nX=numel(ix);faces.nY=numel(iy);
 assert(faces.nX+faces.nY>0,'No eligible radial 450-km crossing faces.');
end
function [Q,coverage,nfaces,ngood]=boundaryFreshwaterTransport( ...
              S,U,V,Z,H,face,Sref)
 % Flux positive OUTWARD across radial portion of the 450-km boundary.
 % Face-centred quantities are approximated from adjacent cell centres.
 % Does NOT include the 200-m isobath boundary, coastal boundaries, ice,
 % vertical exchange, or submonthly covariance. Not a closed water budget.
 fx=integrateFaceSet(S,U,Z,H,face.x_i,face.x_j,1, ...
                     face.x_sign,face.x_len,Sref);
 fy=integrateFaceSet(S,V,Z,H,face.y_i,face.y_j,2, ...
                     face.y_sign,face.y_len,Sref);
 nfaces=face.nX+face.nY;
 ngood=sum(isfinite(fx))+sum(isfinite(fy));
 len=[face.x_len;face.y_len];
 f=[fx;fy];good=isfinite(f);
 coverage=sum(len(good))/max(eps,sum(len));
 Q=sum(f(good));
 if ~any(good),Q=NaN;end
end
function faceFlux=integrateFaceSet(S,V,Z,H,i,j,orientation,sgn,len,Sref)
 n=numel(i);faceFlux=nan(n,1);
 if n==0,return;end
 sz=size(H);id1=sub2ind(sz,i,j);
 if orientation==1,id2=sub2ind(sz,i+1,j);
 else,id2=sub2ind(sz,i,j+1);end
 h=min(H(id1),H(id2));
 accum=zeros(n,1);bad=false(n,1);
 for k=1:numel(Z)-1
  z1=Z(k);z2=Z(k+1);
  dz=max(0,min(h,z2)-z1);
  active=dz>1e-8;
  if ~any(active),continue;end
  s1=S(:,:,k);s2=S(:,:,k+1);v1=V(:,:,k);v2=V(:,:,k+1);
  ss1=(s1(id1)+s1(id2))/2;
  ss2=(s2(id1)+s2(id2))/2;
  uv1=(v1(id1)+v1(id2))/2;
  uv2=(v2(id1)+v2(id2))/2;
  full=h>=z2-1e-8;
  valid1=isfinite(ss1)&ss1>=0&ss1<=45&isfinite(uv1)&abs(uv1)<5;
  valid2=isfinite(ss2)&ss2>=0&ss2<=45&isfinite(uv2)&abs(uv2)<5;
  goodFull=active&full&valid1&valid2;
  goodPart=active&~full&valid1;
  bad=bad|(active&~(goodFull|goodPart));
  accum(goodFull)=accum(goodFull)+dz(goodFull).* ...
   (.5*(uv1(goodFull)+uv2(goodFull))).* ...
   (1-.5*(ss1(goodFull)+ss2(goodFull))/Sref);
  accum(goodPart)=accum(goodPart)+dz(goodPart).* ...
   uv1(goodPart).*(1-ss1(goodPart)/Sref);
 end
 good=~bad&h>0;
 faceFlux(good)=accum(good).*sgn(good).*len(good);
end
