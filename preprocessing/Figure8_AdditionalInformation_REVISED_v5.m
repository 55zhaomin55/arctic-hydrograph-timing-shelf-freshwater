%% FIGURE 6 | ADDITIONAL INFORMATION FROM TIMING AND ANTECEDENT SHELF FRESHWATER
% Three-panel comparison using conventional ordinary least-squares (OLS) models.
% Main models use seasonal discharge magnitude (Q) as the baseline predictor.
% Timing (temporal centroid) and April shelf freshwater volume (April FWV) are
% added separately and jointly to test their incremental predictive information.
% Leave-one-year-out cross-validation (LOYO-CV) is retained for prediction;
% wind-adjusted models are calculated as a sensitivity check, not the main model.
% TOPAZ April FWV uses the primary fixed-Z linear bottom closure and the common
% 84-month valid-cell mask shared with the constant-bottom alternative.
% No PCA, ridge penalty, conditional randomization, or CSV export is used.
% Table 1 values (full-sample gains and year-deletion ranges) are printed directly.
% This can be slow (84 TOPAZ monthly files + ERA5 + ESA CCI).
clear;clc;close all;
%% 0. Paths, fixed settings
cfg = openresearch_config();
OUT  = cfg.processedOutputRoot;
if ~isfolder(OUT), mkdir(OUT); end
RIVER = cfg.dailyDischargeMat;
ESA_DIR = cfg.esaDir;
WIND_FILE = cfg.windFile;
TOPAZ_DIR = cfg.topazDir;
assert(isfile(RIVER),'Unified daily discharge.mat absent: %s',RIVER);
assert(isfolder(ESA_DIR),'Original ESA CCI folder absent: %s',ESA_DIR);
assert(isfile(WIND_FILE),'Original ERA5 wind file absent: %s',WIND_FILE);
assert(isfolder(TOPAZ_DIR),'Original TOPAZ4 folder absent: %s',TOPAZ_DIR);

YEARS=(2010:2023)'; NY=numel(YEARS);
TOPAZ_MONTHS=4:9; NT=NY*numel(TOPAZ_MONTHS);
SYSTEMS={'Mackenzie-Beaufort','Kolyma-East Siberian', ...
         'Lena-Laptev','Ob-Yenisei-Kara'};
SHORT={'Mackenzie','Kolyma','Lena','Kara'}; % concise names for command-window diagnostics
SYS_DISPLAY={'Mackenzie-Beaufort','Kolyma-East Siberian', ...
             'Lena-Laptev','Ob-Yenisei-Kara'};
% Two-line rendering keeps the full SYS_DISPLAY names readable in compact panels.
SYS_LABEL_LINES={sprintf('Mackenzie-\nBeaufort'), ...
                 sprintf('Kolyma-East\nSiberian'), ...
                 sprintf('Lena-\nLaptev'), ...
                 sprintf('Ob-Yenisei-\nKara')};
GROUPS={1,3,4,[5 6]};
MOUTH_LON={-136.5,160,130,[80 70]};
MOUTH_LAT={69.5,70,72,[73 73]};
NS=4;
RADIUS_KM=450;
SSS_STABLE=0.60; SSS_MIN_PIX=12; SSS_MIN_COVER=0.45;
WIND_MIN_FRAC=0.70;
TOPAZ_BATH_MIN=5; TOPAZ_BATH_MAX=200;
TOPAZ_ZMAX=50; TOPAZ_SREF=34.8; TOPAZ_MIN_COMMON=30;
READ_CURRENTS=false; % current diagnostics are not required for Figure 6

fprintf('\n=== Oceanic filtering diagnostics: original data 2010-2023 ===\n');

%% 1. Unified daily ArcticGRO: May-Aug freshwater quantity & shape metrics
% Phase-2 audited primary policy:
%   - retain all finite, nonnegative daily discharge values;
%   - A/P/blank flags are provenance only, not exclusion filters;
%   - do not interpolate missing days or rescale incomplete months;
%   - require 100% daily coverage in each May-August month for every river
%     contributing to a river-shelf system.
% Monthly volume = sum(Q_daily) * 86400 / 1e9, in km^3.

D=load(RIVER,'date','discharge','river_names');
assert(all(isfield(D,{'date','discharge','river_names'})), ...
    'Unified discharge.mat must contain date, discharge and river_names.');

if isdatetime(D.date)
    dateDaily=D.date(:);
else
    % Phase-2 audit confirmed numeric dates are MATLAB serial datenums.
    dateDaily=datetime(double(D.date(:)),'ConvertFrom','datenum');
end
Qdaily=double(D.discharge);

assert(size(Qdaily,1)==numel(dateDaily) && size(Qdaily,2)==6, ...
    'Unexpected daily discharge dimensions; expected [daily records x 6 rivers].');
assert(all(~isnat(dateDaily)),'Daily discharge date vector contains invalid dates.');
assert(all(diff(dateDaily)>days(0)), ...
    'Daily dates are not strictly increasing or contain duplicates.');
if any(diff(dateDaily)~=days(1))
    warning(['Daily date sequence contains gaps. Monthly coverage will identify ' ...
        'incomplete months; no missing values will be imputed or rescaled.']);
end

expected=["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"];
actual=lower(strip(string(D.river_names(:))));
assert(isequal(actual,lower(expected)), ...
    'Unified discharge.mat river order differs from the expected six-river order.');

MONTHLY_VOLUME_KM3=nan(NY,12,6);
MONTHLY_COVERAGE=nan(NY,12,6);
MONTHLY_VALID_DAYS=zeros(NY,12,6);
MONTHLY_CALENDAR_DAYS=zeros(NY,12,6);

for iy=1:NY
    yy=YEARS(iy);
    for mm=1:12
        inMonth=year(dateDaily)==yy & month(dateDaily)==mm;
        nCalendar=eomday(yy,mm);
        for rr=1:6
            valid=inMonth & isfinite(Qdaily(:,rr)) & Qdaily(:,rr)>=0;
            nValid=nnz(valid);
            MONTHLY_VALID_DAYS(iy,mm,rr)=nValid;
            MONTHLY_CALENDAR_DAYS(iy,mm,rr)=nCalendar;
            MONTHLY_COVERAGE(iy,mm,rr)=nValid/nCalendar;
            MONTHLY_VOLUME_KM3(iy,mm,rr)= ...
                sum(Qdaily(valid,rr))*86400/1e9;
        end
    end
end

Q=nan(NY,NS);
SHAPE=nan(NY,4,NS);
for s=1:NS
    for iy=1:NY
        rawQ=reshape(double(MONTHLY_VOLUME_KM3(iy,5:8,GROUPS{s})),4,[]);
        cover=reshape(double(MONTHLY_COVERAGE(iy,5:8,GROUPS{s})),4,[]);
        if all(isfinite(rawQ(:))) && all(rawQ(:)>=0) && ...
           all(isfinite(cover(:))) && all(cover(:)>=1-1e-12)
            % Kara is the sum of Yenisei and Ob monthly volumes.
            v=sum(rawQ,2);
            if sum(v)>0
                Q(iy,s)=sum(v);
                SHAPE(iy,:,s)=v(:)'/sum(v);
            end
        end
    end
end

% Verify the Kolyma case against the Phase-2 independent discharge audit.
i2019=find(YEARS==2019,1);
i2022=find(YEARS==2022,1);
assert(~isempty(i2019)&&~isempty(i2022)&& ...
    all(isfinite(Q([i2019 i2022],2))), ...
    'Kolyma 2019/2022 discharge totals are unavailable.');
kolymaQ=Q([i2019 i2022],2);
kolymaDiffPct=100*abs(diff(kolymaQ))/mean(kolymaQ);
fprintf('Unified discharge.mat: Kolyma 2019 = %.7f km^3; 2022 = %.7f km^3; difference = %.4f%%\n', ...
    kolymaQ(1),kolymaQ(2),kolymaDiffPct);
fprintf('Complete May-August years: ');
for s=1:NS
    fprintf('%s=%d ',SHORT{s},nnz(isfinite(Q(:,s))));
end
fprintf('\n');

%% 2. Original ESA CCI: September SSS with quality checks
satSample=locateESA(ESA_DIR,2010,9);
LON_ESA=double(ncread(satSample,'lon'));
LAT_ESA=double(ncread(satSample,'lat'));
assert(isequal(size(LON_ESA),size(LAT_ESA)), ...
       'ESA CCI original lon/lat grids do not match.');
[nxESA,nyESA]=size(LON_ESA);
roiFull=false(nxESA,nyESA,NS);
for s=1:NS
    region=false(nxESA,nyESA);
    for j=1:numel(MOUTH_LON{s})
        region=region | (gcKm(LON_ESA,LAT_ESA, ...
            MOUTH_LON{s}(j),MOUTH_LAT{s}(j))<=RADIUS_KM);
    end
    roiFull(:,:,s)=region;
end
idsESA=find(any(roiFull,3)&isfinite(LON_ESA)&isfinite(LAT_ESA));
lonESA=LON_ESA(idsESA);latESA=LAT_ESA(idsESA);
nESA=numel(idsESA);
roi=false(nESA,NS);
for s=1:NS
    layer=roiFull(:,:,s);
    roi(:,s)=layer(idsESA);
end
Sraw=nan(nESA,NY,'single');
for iy=1:NY
    yr=YEARS(iy); fn=locateESA(ESA_DIR,yr,9);
    t=double(ncread(fn,'time'));
    d=datetime(1970,1,1)+days(t(1));
    assert(year(d)==yr && month(d)==9,'ESA CCI time mismatch: %s',fn);
    a=readESA2D(fn,'sss',nxESA,nyESA);
    qc=readESA2D(fn,'sss_qc',nxESA,nyESA);
    ice=readESA2D(fn,'isc_qc',nxESA,nyESA);
    land=readESA2D(fn,'lsc_qc',nxESA,nyESA);
    valid=isfinite(a)&a>=0&a<=45 & qc==0 & ice==0 & land==0;
    tmp=a(idsESA);tmp(~valid(idsESA))=NaN;
    Sraw(:,iy)=single(tmp);
    fprintf('  ESA CCI September %04d: QC complete\n',yr);
end

% Use September SSS anomalies, consistent with Figure S2 and the manuscript's
% interannual-anomaly interpretation. Pixel climatology is calculated over 2010-2023.
SSS=nan(NY,NS); SSS_COVER=nan(NY,NS);SSS_VALID=zeros(NY,NS);
REF=false(nESA,NS);REFN=zeros(NS,1);
PIXEL_CLIM=mean(double(Sraw),2,'omitnan');
SSS_ANOM_PIX=double(Sraw)-PIXEL_CLIM;
for s=1:NS
    stableSSSPixels=roi(:,s) & sum(isfinite(Sraw),2)>=ceil(SSS_STABLE*NY);
    REF(:,s)=stableSSSPixels;REFN(s)=nnz(stableSSSPixels);
    for iy=1:NY
        ok=stableSSSPixels & isfinite(SSS_ANOM_PIX(:,iy));
        SSS_VALID(iy,s)=nnz(ok);
        SSS_COVER(iy,s)=nnz(ok)/max(1,REFN(s));
        if nnz(ok)>=SSS_MIN_PIX && SSS_COVER(iy,s)>=SSS_MIN_COVER
            SSS(iy,s)=mean(SSS_ANOM_PIX(ok,iy),'omitnan');
        end
    end
    fprintf('%-25s  Sep ESA pixels: %d  valid anomaly years: %d\n', ...
       SYSTEMS{s},REFN(s),nnz(isfinite(SSS(:,s))));
end

%% 3. Original ERA5 May-Aug u10/v10, interpolated onto September ESA pixels
lonWind=double(ncread(WIND_FILE,'longitude'));lonWind=lonWind(:);
latWind=double(ncread(WIND_FILE,'latitude'));latWind=latWind(:);
rawtime=double(ncread(WIND_FILE,'valid_time'));
windDates=datetime(1970,1,1)+seconds(rawtime(:));
assert(all(diff(lonWind)>0),'Original ERA5 longitude must ascend.');
assert(numel(unique(windDates))==numel(windDates),'Duplicate ERA5 months.');

nLon=numel(lonWind);nLat=numel(latWind);
infoU=ncinfo(WIND_FILE,'u10');infoV=ncinfo(WIND_FILE,'v10');
assert(isequal(double(infoU.Size),[nLon nLat numel(windDates)]) && ...
       isequal(double(infoV.Size),[nLon nLat numel(windDates)]), ...
       'ERA5 u10/v10 not lon x lat x time as in original Figure 6.');
qLon=mod(lonESA+180,360)-180;
WU=nan(NY,NS);WV=nan(NY,NS);
WIND_COVER=nan(NY,4,NS);
for iy=1:NY
    perMonthU=nan(4,NS);perMonthV=nan(4,NS);
    for m=5:8
        it=find(year(windDates)==YEARS(iy) & month(windDates)==m);
        assert(numel(it)==1,'Missing/duplicate ERA5 %04d-%02d',YEARS(iy),m);
        u=double(ncread(WIND_FILE,'u10',[1 1 it],[nLon nLat 1]));
        v=double(ncread(WIND_FILE,'v10',[1 1 it],[nLon nLat 1]));
        u=reshape(u,nLon,nLat);v=reshape(v,nLon,nLat);
        if all(diff(latWind)<0)
            ly=flipud(latWind);u=u(:,end:-1:1);v=v(:,end:-1:1);
        else
            assert(all(diff(latWind)>0),'ERA5 latitude not monotonic.');
            ly=latWind;
        end
        % Wrap ERA5 -180..179.75 to periodic longitude +180.
        lx=[lonWind;lonWind(1)+360];
        fu=griddedInterpolant({lx,ly},[u;u(1,:)],'linear','none');
        fv=griddedInterpolant({lx,ly},[v;v(1,:)],'linear','none');
        uq=fu(qLon,latESA);vq=fv(qLon,latESA);
        for s=1:NS
            reference=REF(:,s) & latESA>=min(latWind) & latESA<=max(latWind);
            ok=reference & isfinite(uq)&isfinite(vq);
            WIND_COVER(iy,m-4,s)=nnz(ok)/max(1,REFN(s));
            if nnz(reference)>=SSS_MIN_PIX && nnz(ok)>=SSS_MIN_PIX && ...
                nnz(ok)/max(1,nnz(reference))>=WIND_MIN_FRAC && ...
                nnz(reference)/max(1,REFN(s))>=WIND_MIN_FRAC
                perMonthU(m-4,s)=mean(uq(ok));
                perMonthV(m-4,s)=mean(vq(ok));
            end
        end
    end
    months=(5:8)'; wt=eomday(YEARS(iy)*ones(4,1),months);
    wt=wt/sum(wt);
    for s=1:NS
        if all(isfinite(perMonthU(:,s))) && all(isfinite(perMonthV(:,s)))
            WU(iy,s)=sum(wt.*perMonthU(:,s));
            WV(iy,s)=sum(wt.*perMonthV(:,s));
        end
    end
    fprintf('  ERA5 wind %04d: QC/interpolation complete\n',YEARS(iy));
end

%% 4. Original TOPAZ4: 0-50 m April FWV, common 84-month footprint
f0=locateTOPAZ(TOPAZ_DIR,2010,4);
if READ_CURRENTS
    try
        ncinfo(f0,'vxo');ncinfo(f0,'vyo');
    catch ME
        warning('TOPAZ4 native velocities unavailable, current diagnosis skipped: %s',ME.message);
        READ_CURRENTS=false;
    end
end
lonT=double(ncread(f0,'longitude'));
latT=double(ncread(f0,'latitude'));
bathT=double(ncread(f0,'model_depth'));
assert(isequal(size(lonT),size(latT),size(bathT)), ...
    'TOPAZ original lon/lat/bathymetry grid mismatch.');
xT=double(ncread(f0,'x'));yT=double(ncread(f0,'y'));
zT=double(ncread(f0,'depth')); zT=zT(:);
assert(isequal(size(lonT),[numel(xT) numel(yT)]), ...
    'Unexpected TOPAZ x/y dimensions.');
nz=find(zT>=TOPAZ_ZMAX,1,'first');
assert(~isempty(nz) && nz>=2 && abs(zT(1))<1e-6, ...
    'TOPAZ depth levels must extend from 0 to at least 50 m.');
z=zT(1:nz);
dx=abs(median(diff(xT)))*100;
dy=abs(median(diff(yT)))*100;
areaT=dx*dy*((1+sind(latT))/2).^2; % km2 on TOPAZ grid
REG=struct([]);
for s=1:NS
    dmin=inf(size(lonT));
    for j=1:numel(MOUTH_LON{s})
        dmin=min(dmin,gcKm(lonT,latT,MOUTH_LON{s}(j),MOUTH_LAT{s}(j)));
    end
    wet=dmin<=RADIUS_KM & isfinite(bathT) & ...
        bathT>=TOPAZ_BATH_MIN & bathT<=TOPAZ_BATH_MAX & ...
        isfinite(lonT) & isfinite(latT);
    [ii,jj]=find(wet);
    assert(~isempty(ii),'No TOPAZ4 shelf cells for %s',SYSTEMS{s});
    ix=min(ii):max(ii); iy2=min(jj):max(jj);
    REG(s).ix=ix;REG(s).iy=iy2;
    REG(s).wet=wet(ix,iy2);
    REG(s).ids=find(REG(s).wet);
    REG(s).bath=min(bathT(ix,iy2),TOPAZ_ZMAX);
    REG(s).area=areaT(ix,iy2);
    REG(s).FWC_A=nan(numel(REG(s).ids),NT,'single'); % constant-bottom check
    REG(s).FWC_C=nan(numel(REG(s).ids),NT,'single'); % Phase-3 primary linear-bottom closure
    REG(s).UR=nan(numel(REG(s).ids),NT,'single');
    if READ_CURRENTS
        xx=lonT(ix,iy2);yy=latT(ix,iy2);
        [ex,nxhat,ey,nyhat]=gridUnitVectors(xx,yy);
        REG(s).ex=ex;REG(s).nxhat=nxhat;
        REG(s).ey=ey;REG(s).nyhat=nyhat;
        nearestDist=inf(size(xx));which=ones(size(xx));
        for jj=1:numel(MOUTH_LON{s})
            thisDist=gcKm(xx,yy,MOUTH_LON{s}(jj),MOUTH_LAT{s}(jj));
            better=thisDist<nearestDist;
            nearestDist(better)=thisDist(better);
            which(better)=jj;
        end
        rrE=nan(size(xx));rrN=nan(size(xx));
        for jj=1:numel(MOUTH_LON{s})
            [ee,nn]=radialUnit(xx,yy,MOUTH_LON{s}(jj),MOUTH_LAT{s}(jj));
            mask=which==jj;rrE(mask)=ee(mask);rrN(mask)=nn(mask);
        end
        REG(s).radialE=rrE;REG(s).radialN=rrN;
    end
end

TY=zeros(NT,1); TM=zeros(NT,1);t=0;
for iy=1:NY
    for im=1:numel(TOPAZ_MONTHS)
        yr=YEARS(iy);mo=TOPAZ_MONTHS(im);t=t+1;
        fn=locateTOPAZ(TOPAZ_DIR,yr,mo);
        for s=1:NS
            ix=REG(s).ix;iy2=REG(s).iy;
            sal=readTOPAZcube(fn,'so',ix,iy2,nz);
            fwcA=calcFWCConstantBottom(sal,z,REG(s).bath,REG(s).wet,TOPAZ_SREF);
            fwcC=calcFWCLinearBottom(sal,z,REG(s).bath,REG(s).wet,TOPAZ_SREF);
            REG(s).FWC_A(:,t)=single(fwcA(REG(s).ids));
            REG(s).FWC_C(:,t)=single(fwcC(REG(s).ids));
            if READ_CURRENTS && mo>=5 && mo<=8
                nx=numel(ix);ny=numel(iy2);
                uu=double(ncread(fn,'vxo',[ix(1) iy2(1) 1 1],[nx ny 1 1]));
                vv=double(ncread(fn,'vyo',[ix(1) iy2(1) 1 1],[nx ny 1 1]));
                uu=reshape(uu,nx,ny);vv=reshape(vv,nx,ny);
                valid=isfinite(uu)&isfinite(vv)&abs(uu)<5&abs(vv)<5&...
                      isfinite(fwc)&REG(s).wet;
                ue=uu.*REG(s).ex+vv.*REG(s).ey;
                vn=uu.*REG(s).nxhat+vv.*REG(s).nyhat;
                ur=ue.*REG(s).radialE+vn.*REG(s).radialN;
                ur(~valid)=NaN;
                REG(s).UR(:,t)=single(ur(REG(s).ids));
            end
        end
        TY(t)=yr; TM(t)=mo;
    end
    fprintf('  TOPAZ4 original 0-50 m FWC %04d complete (%d/%d)\n', ...
        YEARS(iy),iy,NY);
end
FWV_Apr=nan(NY,NS);                 % Primary: fixed-Z linear bottom closure
FWV_Apr_ConstantBottom=nan(NY,NS); % Alternative bottom closure for sensitivity
COMMON_CELLS=zeros(NS,1);COMMON_AREA=nan(NS,1);
for s=1:NS
    FA=double(REG(s).FWC_A);
    FC=double(REG(s).FWC_C);

    % Use the same fixed footprint valid throughout all 84 months under
    % both bottom-closure implementations.
    common=all(isfinite(FA),2)&all(isfinite(FC),2);
    COMMON_CELLS(s)=nnz(common);
    assert(COMMON_CELLS(s)>=TOPAZ_MIN_COMMON, ...
        '%s has too few common 84-month shelf cells.',SYSTEMS{s});

    pixArea=REG(s).area(REG(s).ids);
    stableArea=pixArea(common);
    COMMON_AREA(s)=sum(stableArea);
    valsA=sum(FA(common,:).*stableArea,1)/1000;
    valsC=sum(FC(common,:).*stableArea,1)/1000;

    for iy=1:NY
        aprId=find(TY==YEARS(iy) & TM==4);
        assert(numel(aprId)==1,'TOPAZ April indexing mismatch.');
        FWV_Apr_ConstantBottom(iy,s)=valsA(aprId);
        FWV_Apr(iy,s)=valsC(aprId);
    end

    fprintf('%-25s common 84-month cells: %d; area %.0f km2; max April closure difference %.4f km3\n', ...
        SYSTEMS{s},COMMON_CELLS(s),COMMON_AREA(s), ...
        max(abs(valsC(1:6:end)-valsA(1:6:end))));
end


%% 5. Four simple OLS models: Q, timing, and antecedent shelf freshwater
% M0: Q
% M1: Q + temporal centroid
% M2: Q + April FWV
% M3: Q + temporal centroid + April FWV
% All four models use the same complete-case years within each system.
% LOYO-CV R2 is used as a predictive comparison; no causal interpretation.
N=nan(NS,1);
CVR2=nan(NS,4);
GAIN_TIMING=nan(NS,1); GAIN_APRIL=nan(NS,1);
GAIN_TIMING_GIVEN_APRIL=nan(NS,1); GAIN_APRIL_GIVEN_TIMING=nan(NS,1);
WIND_CVR2=nan(NS,4); WIND_N=nan(NS,1);
% Year-deletion sensitivity for the four incremental gains:
% [Timing, April FWV, Timing|April FWV, April FWV|Timing].
YDEL_GAINS=nan(NS,NY,4);

for si=1:NS
    y=double(SSS(:,si));
    q=double(Q(:,si));
    a=double(FWV_Apr(:,si));
    h=double(SHAPE(:,:,si));
    centroid=sum(h.*repmat(1:4,NY,1),2);

    % Primary complete-case sample. Wind is not required for the main models.
    ids=find(isfinite(y)&isfinite(q)&isfinite(a)&isfinite(centroid));
    n=numel(ids);N(si)=n;
    if n<9
        warning('%s has only %d complete years; OLS/LOYO results are not stable.',SYSTEMS{si},n);
        continue;
    end

    yy=y(ids); qq=q(ids); aa=a(ids); tt=centroid(ids);
    X={qq, [qq tt], [qq aa], [qq tt aa]};
    for m=1:4
        CVR2(si,m)=loyoOLS(X{m},yy);
    end

    % Incremental LOYO-CV information relative to Q-only baseline.
    GAIN_TIMING(si)=CVR2(si,2)-CVR2(si,1);
    GAIN_APRIL(si)=CVR2(si,3)-CVR2(si,1);
    % Conditional increments: add one predictor after the other is present.
    GAIN_TIMING_GIVEN_APRIL(si)=CVR2(si,4)-CVR2(si,3);
    GAIN_APRIL_GIVEN_TIMING(si)=CVR2(si,4)-CVR2(si,2);

    % Year-deletion sensitivity: remove each complete-case year in turn,
    % then rerun the full LOYO-CV procedure for all four nested OLS models.
    % The resulting min-max ranges are sensitivity ranges, NOT confidence intervals.
    for idrop=1:n
        keep=true(n,1);
        keep(idrop)=false;
        qd=qq(keep); ad=aa(keep); td=tt(keep); yd=yy(keep);
        Xd={qd,[qd td],[qd ad],[qd td ad]};
        cvd=nan(1,4);
        for md=1:4
            cvd(md)=loyoOLS(Xd{md},yd);
        end
        YDEL_GAINS(si,idrop,1)=cvd(2)-cvd(1);
        YDEL_GAINS(si,idrop,2)=cvd(3)-cvd(1);
        YDEL_GAINS(si,idrop,3)=cvd(4)-cvd(3);
        YDEL_GAINS(si,idrop,4)=cvd(4)-cvd(2);
    end

    % Wind-adjusted sensitivity: Q + u10 + v10, then add timing/FWV.
    % This is deliberately secondary because annual sample sizes are small.
    u=double(WU(:,si)); v=double(WV(:,si));
    idw=find(isfinite(y)&isfinite(q)&isfinite(a)&isfinite(centroid)& ...
             isfinite(u)&isfinite(v));
    WIND_N(si)=numel(idw);
    if numel(idw)>=12
        yw=y(idw); qw=q(idw); aw=a(idw); tw=centroid(idw);
        uw=u(idw); vw=v(idw);
        Xw={ [qw uw vw], [qw uw vw tw], ...
             [qw uw vw aw], [qw uw vw tw aw] };
        for m=1:4
            WIND_CVR2(si,m)=loyoOLS(Xw{m},yw);
        end
    end

    fprintf('\n%s (N=%d):\n',SYSTEMS{si},n);
    fprintf('  LOYO-CV R2: Q=%+.3f; Q+Timing=%+.3f; Q+AprilFWV=%+.3f; Q+both=%+.3f\n', ...
        CVR2(si,1),CVR2(si,2),CVR2(si,3),CVR2(si,4));
    fprintf('  Incremental gains: Timing=%+.3f; AprilFWV=%+.3f; Timing|April=%+.3f; April|Timing=%+.3f\n', ...
        GAIN_TIMING(si),GAIN_APRIL(si),GAIN_TIMING_GIVEN_APRIL(si),GAIN_APRIL_GIVEN_TIMING(si));
    if all(isfinite(WIND_CVR2(si,:)))
        fprintf('  Wind-adjusted sensitivity (N=%d): Q+wind=%+.3f; +Timing=%+.3f; +April=%+.3f; +both=%+.3f\n', ...
            WIND_N(si),WIND_CVR2(si,1),WIND_CVR2(si,2),WIND_CVR2(si,3),WIND_CVR2(si,4));
    else
        fprintf('  Wind-adjusted sensitivity unavailable (N=%d).\n',WIND_N(si));
    end
end

assert(all(isfinite(CVR2(:))), ...
    'At least one system has insufficient complete years for the four main OLS models.');

% Report model-fit diagnostics in the MATLAB command window only.
expectedN=[12 13 14 14];
if ~isequal(N(:)',expectedN)
    warning('Complete-case sample sizes are [%s], rather than the previously audited [12 13 14 14]. Check source coverage.', ...
        num2str(N(:)'));
end

%% 5b. Print Table 1 directly in the MATLAB Command Window (no CSV)
% Each entry is: full-sample incremental LOYO-CV R2 [year-deletion minimum, maximum].
% The four columns are all on the same scale and have consistent definitions.
fprintf('\n');
fprintf('TABLE 1. Incremental predictive information and year-deletion sensitivity\n');
fprintf('All entries: full-sample Delta LOYO-CV R2 [year-deletion min, max]\n');
fprintf('Year-deletion ranges are sensitivity ranges, not confidence intervals.\n\n');

header = sprintf('%-25s | %-27s | %-27s | %-29s | %-29s\n', ...
    'River-shelf system','Timing','April FWV','Timing | April FWV','April FWV | Timing');
fprintf('%s',header);
fprintf('%s\n',repmat('-',1,length(strtrim(header))));

for si=1:NS
    valsFull=[GAIN_TIMING(si), GAIN_APRIL(si), ...
              GAIN_TIMING_GIVEN_APRIL(si), GAIN_APRIL_GIVEN_TIMING(si)];
    cellText=cell(1,4);
    for jj=1:4
        v=squeeze(YDEL_GAINS(si,:,jj));
        v=v(isfinite(v));
        if isempty(v)
            vmin=NaN; vmax=NaN;
        else
            vmin=min(v); vmax=max(v);
        end
        cellText{jj}=sprintf('%+.3f [%+.3f, %+.3f]', ...
            valsFull(jj),vmin,vmax);
    end
    fprintf('%-25s | %-27s | %-27s | %-29s | %-29s\n', ...
        SYS_DISPLAY{si},cellText{1},cellText{2},cellText{3},cellText{4});
end
fprintf('\n');

%% 6. Three-panel Figure 6: two information sources and their combination (v3 labels/layout)
% (a) Incremental LOYO-CV R2 beyond seasonal discharge magnitude (Q).
% (b) Conditional incremental gains after accounting for the other predictor.
% (c) Absolute LOYO-CV R2 for the four nested models.
INK=[40 51 60]/255;
MUTED=[112 124 133]/255;
GRID=[218 225 229]/255;
BLUE=[48 107 149]/255;
GREEN=[100 150 135]/255;
ORANGE=[200 113 76]/255;
GRAY=[105 119 132]/255;

fig=figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[2 2 18.0 13.0]);
axA=axes('Parent',fig,'Position',[.085 .635 .365 .255]);
axB=axes('Parent',fig,'Position',[.575 .635 .345 .255]);
axC=axes('Parent',fig,'Position',[.105 .165 .805 .365]);
for ax=[axA axB axC]
    set(ax,'FontName','Arial','FontSize',7.8,'LineWidth',.75, ...
        'TickDir','out','Box','off','XColor',INK,'YColor',INK, ...
        'GridColor',GRID,'GridAlpha',.35,'Layer','top');
    hold(ax,'on'); grid(ax,'on');
end

x=1:NS;off=.12;mkSize=6.0;

% (a) Incremental information beyond Q-only baseline.
hT=plot(axA,x-off,GAIN_TIMING,'o','LineStyle','none', ...
    'MarkerSize',mkSize,'MarkerFaceColor',BLUE,'MarkerEdgeColor','w');
hA=plot(axA,x+off,GAIN_APRIL,'s','LineStyle','none', ...
    'MarkerSize',mkSize,'MarkerFaceColor',GREEN,'MarkerEdgeColor','w');
yline(axA,0,':','Color',MUTED,'LineWidth',.85,'HandleVisibility','off');
set(axA,'XTick',x,'XTickLabel',{},'XLim',[.55 NS+.45]);
ylabel(axA,'Incremental LOYO-CV R^2','FontName','Arial','FontSize',8.0);
legend(axA,[hT hA],{'Hydrograph timing','April shelf FWV'}, ...
    'Location','southeast','Box','off','FontName','Arial','FontSize',7.0);

% (b) Conditional incremental information: each predictor added after the other.
hT2=plot(axB,x-off,GAIN_TIMING_GIVEN_APRIL,'o','LineStyle','none', ...
    'MarkerSize',mkSize,'MarkerFaceColor',BLUE,'MarkerEdgeColor','w');
hA2=plot(axB,x+off,GAIN_APRIL_GIVEN_TIMING,'s','LineStyle','none', ...
    'MarkerSize',mkSize,'MarkerFaceColor',GREEN,'MarkerEdgeColor','w');
yline(axB,0,':','Color',MUTED,'LineWidth',.85,'HandleVisibility','off');
set(axB,'XTick',x,'XTickLabel',{},'XLim',[.55 NS+.45]);
ylabel(axB,'Conditional LOYO-CV R^2 change','FontName','Arial','FontSize',7.8);
lgB=legend(axB,[hT2 hA2],{'Timing after April FWV','April FWV after timing'}, ...
    'Location','southeast','Box','off','FontName','Arial','FontSize',6.8);
% Nudge panel (b) legend slightly right to separate it from nearby data markers.
lgB.Units='normalized';
posB=lgB.Position;
posB(1)=min(posB(1)+0.035,0.985-posB(3));
lgB.Position=posB;

% Use a common y-range for panels (a) and (b), centered on zero.
valsAB=[GAIN_TIMING;GAIN_APRIL;GAIN_TIMING_GIVEN_APRIL;GAIN_APRIL_GIVEN_TIMING];
lo=min([valsAB;0]);hi=max([valsAB;0]);pad=max(.06,.14*(hi-lo));
yLimAB=[lo-pad hi+pad];
ylim(axA,yLimAB);ylim(axB,yLimAB);

% (c) Absolute predictive performance of the four nested models.
modelColors=[GRAY;BLUE;GREEN;ORANGE];
modelMarkers={'o','s','^','d'};
modelOffsets=[-.24 -.08 .08 .24];
hh=gobjects(1,4);
for m=1:4
    hh(m)=plot(axC,x+modelOffsets(m),CVR2(:,m), ...
        'LineStyle','none','Marker',modelMarkers{m}, ...
        'Color',modelColors(m,:),'MarkerFaceColor',modelColors(m,:), ...
        'MarkerSize',5.6);
end
yline(axC,0,':','Color',MUTED,'LineWidth',.85,'HandleVisibility','off');
set(axC,'XTick',x,'XTickLabel',{},'XLim',[.55 NS+.45]);
ylabel(axC,'LOYO-CV R^2','FontName','Arial','FontSize',8.0);

% Full river-shelf system names on all three x-axes, split across two lines.
% This preserves the requested SYS_DISPLAY wording without label collisions.
addSystemLabels(axA,SYS_LABEL_LINES,6.5,-0.105);
addSystemLabels(axB,SYS_LABEL_LINES,6.5,-0.105);
addSystemLabels(axC,SYS_LABEL_LINES,7.0,-0.105);

legend(axC,hh,{'Q','Q + timing','Q + April FWV','Q + both'}, ...
    'Location','southeast','Orientation','vertical', ...
    'Box','off','FontName','Arial','FontSize',7.1);

% Panel labels.
for k=1:3
    ax=[axA axB axC];
    text(ax(k),0,1.035,sprintf('(%c)',char('a'+k-1)), ...
        'Units','normalized','FontName','Arial','FontSize',10.5, ...
        'FontWeight','bold','Color',INK,'Clipping','off');
end

% Small sample-size note, outside the data region but inside the figure.
% The same annual observations are used for all four models within each system.
for si=1:NS
    fprintf('%s: common annual sample N=%d\n',SHORT{si},N(si));
end

drawnow;
exportgraphics(fig,fullfile(OUT,'Figure8_AdditionalInformation.png'), ...
    'Resolution',600,'BackgroundColor','white');

figureDataDir = fullfile(cfg.processedOutputRoot,'Figure8');
if ~isfolder(figureDataDir), mkdir(figureDataDir); end
savefig(fig,fullfile(figureDataDir,'Figure8.fig'));


fprintf('Figure 8 saved: %s\n',fullfile(OUT,'Figure8_AdditionalInformation.png'));

function addSystemLabels(ax,labels,fontSize,yOffset)
% Draw full system names as two-line text objects below the x-axis.
% Text objects avoid MATLAB version-dependent newline handling in XTickLabel.
    xl=xlim(ax);
    for k=1:numel(labels)
        xn=(k-xl(1))/diff(xl);
        text(ax,xn,yOffset,labels{k},'Units','normalized', ...
            'HorizontalAlignment','center','VerticalAlignment','top', ...
            'FontName','Arial','FontSize',fontSize,'Color',ax.XColor, ...
            'Interpreter','none','Clipping','off');
    end
end

function cvR2=loyoOLS(X,y)
% Leave-one-year-out prediction using ordinary least squares (no penalty).
    X=double(X);y=double(y(:));n=numel(y);
    pred=nan(n,1);
    for i=1:n
        tr=true(n,1);tr(i)=false;
        Xtr=X(tr,:);ytr=y(tr);
        mu=mean(Xtr,1);sd=std(Xtr,0,1);sd(~isfinite(sd)|sd<1e-10)=1;
        Ztr=(Xtr-mu)./sd;
        ymu=mean(ytr);ysd=std(ytr,0,1);if ~isfinite(ysd)||ysd<1e-10,ysd=1;end
        b=[ones(sum(tr),1),Ztr]\((ytr-ymu)/ysd);
        zte=(X(i,:)-mu)./sd;
        pred(i)=ymu+ysd*[1 zte]*b;
    end
    sst=sum((y-mean(y)).^2);
    if sst<=eps,cvR2=NaN;else,cvR2=1-sum((y-pred).^2)/sst;end
end

function fn=locateESA(folder,yr,mo)
    pattern=sprintf('*-%04d%02d15-fv5.5.nc',yr,mo);
    ff=dir(fullfile(folder,sprintf('%04d',yr),pattern));
    assert(numel(ff)==1,'Missing/duplicate ESA CCI %04d-%02d in %s', ...
       yr,mo,fullfile(folder,sprintf('%04d',yr)));
    fn=fullfile(ff(1).folder,ff(1).name);
end
function a=readESA2D(filename,v,nx,ny)
    a=double(ncread(filename,v,[1 1 1],[nx ny 1]));
    a=reshape(a,nx,ny);
    a(~isfinite(a)|abs(a)>1e10)=NaN;
end
function fn=locateTOPAZ(folder,yr,mo)
    pat=sprintf('*_%04d%02d15_*.nc',yr,mo);
    ff=dir(fullfile(folder,sprintf('%04d',yr),pat));
    assert(numel(ff)==1,'Missing/duplicate TOPAZ4 %04d-%02d',yr,mo);
    fn=fullfile(ff(1).folder,ff(1).name);
    t=double(ncread(fn,'time'));
    d=datetime(1950,1,1)+hours(t(1));
    assert(year(d)==yr&&month(d)==mo,'TOPAZ time mismatch: %s',fn);
end
function d=gcKm(lon,lat,lon0,lat0)
    dl=mod(lon-lon0+180,360)-180;
    hav=sind((lat-lat0)/2).^2+cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    d=2*6371*asin(sqrt(max(0,min(1,hav))));
end
function S=readTOPAZcube(fn,name,ix,iy,nz)
    S=double(ncread(fn,name,[ix(1) iy(1) 1 1], ...
       [numel(ix) numel(iy) nz 1]));
    S=reshape(S,numel(ix),numel(iy),nz);
    S(~isfinite(S)|abs(S)>1e10)=NaN;
end
function FWC=calcFWCConstantBottom(S,Z,H,wet,Sref)
% Phase-2 comparison method: trapezoids over complete fixed-Z intervals,
% with a zero-gradient (constant deepest freshwater fraction) bottom tail.
    [nx,ny,nz]=size(S);
    FWC=zeros(nx,ny);
    valid=isfinite(S)&S>=0&S<=45;
    bad=wet&~valid(:,:,1);
    for iz=1:nz-1
        dz=max(0,min(H,Z(iz+1))-Z(iz));
        active=wet&dz>1e-8;
        full=active&H>=Z(iz+1)-1e-8;
        part=active&~full;
        a=S(:,:,iz);b=S(:,:,iz+1);
        va=valid(:,:,iz);vb=valid(:,:,iz+1);
        bad=bad|(full&~(va&vb))|(part&~va);
        ok=full&va&vb;
        FWC(ok)=FWC(ok)+(1-(a(ok)+b(ok))/(2*Sref)).*dz(ok);
        ok=part&va;
        FWC(ok)=FWC(ok)+(1-a(ok)/Sref).*dz(ok);
    end
    FWC(~(wet&~bad&H>0))=NaN;
end

function FWC=calcFWCLinearBottom(S,Z,H,wet,Sref)
% Phase-3 primary method for the distributed fixed-Z product:
% complete intervals are trapezoidal; the unresolved bottom tail is
% linearly extrapolated from the two deepest valid diagnostic depths.
% No clipping/fallback is applied when extrapolated salinity is outside 0-45.
    [nx,ny,nz]=size(S);
    FWC=zeros(nx,ny);
    valid=isfinite(S)&S>=0&S<=45;
    bad=wet&~valid(:,:,1);

    % Complete fixed-depth intervals.
    for iz=1:nz-1
        full=wet&H>=Z(iz+1)-1e-8;
        bad=bad|(full&~(valid(:,:,iz)&valid(:,:,iz+1)));
        ok=full&valid(:,:,iz)&valid(:,:,iz+1);
        a=S(:,:,iz);b=S(:,:,iz+1);
        FWC(ok)=FWC(ok)+(1-(a(ok)+b(ok))/(2*Sref))*(Z(iz+1)-Z(iz));
    end

    % Partial bottom interval: estimate the local salinity gradient from
    % the two deepest available fixed-Z samples above the local seabed.
    tailMissing=false(nx,ny);
    tailOut=false(nx,ny);
    for iz=2:nz-1
        tail=wet&H>Z(iz)+1e-8&H<Z(iz+1)-1e-8;
        have=valid(:,:,iz-1)&valid(:,:,iz);
        tailMissing=tailMissing|(tail&~have);
        delta=H-Z(iz);
        prev=S(:,:,iz-1);top=S(:,:,iz);
        gradient=(top-prev)/(Z(iz)-Z(iz-1));
        sBottom=top+gradient.*delta;
        physical=isfinite(sBottom)&sBottom>=0&sBottom<=45;
        tailOut=tailOut|(tail&have&~physical);
        ok=tail&have&physical;
        fTop=1-top/Sref;
        fBottom=1-sBottom/Sref;
        FWC(ok)=FWC(ok)+.5*(fTop(ok)+fBottom(ok)).*delta(ok);
    end

    bad=bad|tailMissing|tailOut;
    FWC(~(wet&~bad&H>0))=NaN;
end
