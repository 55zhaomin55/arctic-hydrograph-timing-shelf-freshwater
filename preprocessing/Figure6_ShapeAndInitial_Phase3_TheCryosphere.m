%% FIGURE 6 | Hydrograph timing and antecedent freshwater state
% Updated data/calculation version; original three-panel figure styling retained.
% River discharge is recalculated from the Phase-2 unified daily discharge.mat.
% ESA CCI v5.5 September SSS and ERA5 moda/avgua monthly winds are read directly.
% TOPAZ April FWV uses the Phase-3 primary fixed-Z linear bottom closure and
% the joint 84-month valid-cell mask shared with the constant-bottom check.
% Same complete-case annual sample is used for all seven LOYO ridge models.
% Four shape metrics: centroid, peak share, August share, and fold-specific PC1.
% Predictor standardization, PC1 and ridge coefficients are estimated within
% each training fold. Predictive gains are not interpreted as causal effects.
% This can be slow (84 TOPAZ monthly files + ERA5 + ESA CCI).
clear;clc;close all;
%% 0. Paths, fixed settings
cfg = openresearch_config();
OUT  = fullfile(cfg.processedOutputRoot,'Figure6');
if ~isfolder(OUT), mkdir(OUT); end
RIVER = cfg.dailyDischargeMat;
PHASE3_DIR = cfg.phase3Dir;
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
SHORT={'Mackenzie','Kolyma','Lena','Kara'};
GROUPS={1,3,4,[5 6]};
MOUTH_LON={-136.5,160,130,[80 70]};
MOUTH_LAT={69.5,70,72,[73 73]};
NS=4;
RADIUS_KM=450;
SSS_STABLE=0.60; SSS_MIN_PIX=12; SSS_MIN_COVER=0.45;
WIND_MIN_FRAC=0.70;
TOPAZ_BATH_MIN=5; TOPAZ_BATH_MAX=200;
TOPAZ_ZMAX=50; TOPAZ_SREF=34.8; TOPAZ_MIN_COMMON=30;
READ_CURRENTS=false; CURRENT_MIN_COVER=0.85;
RIDGE_LAMBDA=2; MIN_CV_YEARS=9;
COLORS=[48 107 149;200 113 76;100 150 135;151 128 171]/255;
MODEL_NAMES={'Q+wind','Q+wind+centroid','Q+wind+peak share', ...
 'Q+wind+August share','Q+wind+PC1','Q+wind+April FWV', ...
 'Q+wind+April FWV+centroid'};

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
FWV_Apr=nan(NY,NS);                 % Phase-3 primary: fixed-Z linear bottom closure
FWV_Apr_ConstantBottom=nan(NY,NS); % Phase-2 alternative/check
MONTHLY_TABLE=table();
COMMON_CELLS=zeros(NS,1);COMMON_AREA=nan(NS,1);
for s=1:NS
    FA=double(REG(s).FWC_A);
    FC=double(REG(s).FWC_C);

    % Match the Phase-2/Phase-3 joint footprint:
    % all 84 months valid under both bottom-closure implementations.
    % The midpoint pseudo-bound implementation is algebraically identical
    % to FA and therefore does not introduce a separate mask.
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

    tmp=table(repmat(string(SYSTEMS{s}),NT,1),TY,TM, ...
       valsA(:),valsC(:),repmat(COMMON_CELLS(s),NT,1), ...
       repmat(COMMON_AREA(s),NT,1), ...
       'VariableNames',{'System','Year','Month', ...
       'FWV_ConstantBottom_km3','FWV_LinearBottom_km3', ...
       'CommonCells84','CommonArea_km2'});
    MONTHLY_TABLE=[MONTHLY_TABLE;tmp]; %#ok<AGROW>

    fprintf('%-25s common 84-month TOPAZ cells: %d, area %.0f km2; max April closure difference %.4f km3\n', ...
       SYSTEMS{s},COMMON_CELLS(s),COMMON_AREA(s), ...
       max(abs(valsC(1:6:end)-valsA(1:6:end))));
end
writetable(MONTHLY_TABLE,fullfile(OUT,'Original_TOPAZ4_FWV_monthly.csv'));

% Save the exact annual inputs and mask statistics used by the LOYO models.
TOPAZ_MASK_SUMMARY=table(string(SYSTEMS(:)),COMMON_CELLS,COMMON_AREA, ...
    'VariableNames',{'System','CommonCells84','CommonArea_km2'});
writetable(TOPAZ_MASK_SUMMARY,fullfile(OUT,'figure6_TOPAZ_joint_mask_summary.csv'));


%% 5. Same-sample LOYO for all seven predefined models
% M0 Q+wind; M1 +centroid; M2 +monthly peak; M3 +Aug share;
% M4 +PC1; M5 +AprilFWV; M6 +AprilFWV+centroid.
NMOD=7; PC1_COL=5;
RESULT=table(); GAIN=table(); PRED=table(); ANNUAL=table();
R2=nan(NS,NMOD);N=nan(NS,1);RMSE=nan(NS,NMOD);
GAIN_SHAPE=nan(NS,4);GAIN_CENT_STATE=nan(NS,2);
for si=1:NS
 y=SSS(:,si); q=Q(:,si);u=WU(:,si);v=WV(:,si);
 a=FWV_Apr(:,si); h=double(SHAPE(:,:,si));
 cen=sum(h.*repmat(1:4,NY,1),2);pk=max(h,[],2);late=h(:,4);
 ids=find(isfinite(y)&isfinite(q)&isfinite(u)&isfinite(v)&...
          isfinite(a)&all(isfinite(h),2));
 n=numel(ids);N(si)=n;
 if n<MIN_CV_YEARS
  warning('%s only %d common years; not fitting models',SYSTEMS{si},n);
  continue;
 end
 pred=nan(NY,NMOD);clim=nan(NY,1);
 for held=ids(:)'
  tr=ids(ids~=held);
  xx=[q(tr),u(tr),v(tr)];xt=[q(held),u(held),v(held)];
  pred(held,1)=ridgePredict(xx,y(tr),xt,RIDGE_LAMBDA);
  pred(held,2)=ridgePredict([xx cen(tr)],y(tr),[xt cen(held)],RIDGE_LAMBDA);
  pred(held,3)=ridgePredict([xx pk(tr)],y(tr),[xt pk(held)],RIDGE_LAMBDA);
  pred(held,4)=ridgePredict([xx late(tr)],y(tr),[xt late(held)],RIDGE_LAMBDA);
  hc=h(tr,:);avgH=mean(hc,1);[~,ss,vv]=svd(hc-avgH,'econ');
  if ss(1,1)>1e-12
   vec=vv(:,1);if vec(4)<vec(1),vec=-vec;end
   score=(hc-avgH)*vec;test=(h(held,:)-avgH)*vec;
   pred(held,5)=ridgePredict([xx score],y(tr),[xt test],RIDGE_LAMBDA);
  else
   pred(held,5)=pred(held,1);
  end
  pred(held,6)=ridgePredict([xx a(tr)],y(tr),[xt a(held)],RIDGE_LAMBDA);
  pred(held,7)=ridgePredict([xx a(tr) cen(tr)],y(tr), ...
                                [xt a(held) cen(held)],RIDGE_LAMBDA);
  clim(held)=mean(y(tr));
 end
 assert(all(all(isfinite(pred(ids,:)))),'Nonfinite LOYO prediction');
 denom=sum((y(ids)-mean(y(ids))).^2);
 for m=1:NMOD
  err=y(ids)-pred(ids,m);
  if denom>0,R2(si,m)=1-sum(err.^2)/denom;end
  RMSE(si,m)=sqrt(mean(err.^2));
  RESULT=[RESULT;table(string(SYSTEMS{si}),m,n,R2(si,m),RMSE(si,m),...
    'VariableNames',{'System','ModelIndex','N','CV_R2','RMSE_PSU'})]; %#ok<AGROW>
 end
 GAIN_SHAPE(si,:)=R2(si,2:5)-R2(si,1);
 GAIN_CENT_STATE(si,:)=[R2(si,2)-R2(si,1),R2(si,7)-R2(si,6)];
 GAIN=[GAIN;table(string(SYSTEMS{si}),n,R2(si,1),R2(si,2),...
 R2(si,3),R2(si,4),R2(si,5),R2(si,6),R2(si,7),...
 GAIN_SHAPE(si,1),GAIN_SHAPE(si,2),GAIN_SHAPE(si,3),GAIN_SHAPE(si,4),...
 GAIN_CENT_STATE(si,2),...
 'VariableNames',{'System','N','R2_QWind','R2_Centroid','R2_PeakShare',...
 'R2_AugShare','R2_PC1','R2_AprilState','R2_StateAndTiming',...
 'Gain_Centroid','Gain_PeakShare','Gain_AugShare','Gain_PC1',...
 'Gain_TimingGivenInitial'})]; %#ok<AGROW>
 for iy=1:NY
  PRED=[PRED;table(string(SYSTEMS{si}),YEARS(iy),y(iy),...
   pred(iy,1),pred(iy,2),pred(iy,3),pred(iy,4),pred(iy,5),...
   pred(iy,6),pred(iy,7),...
   'VariableNames',{'System','Year','SSS_Anomaly_PSU','Pred_QWind',...
   'Pred_Centroid','Pred_PeakShare','Pred_AugShare','Pred_PC1',...
   'Pred_AprState','Pred_AprStateTiming'})]; %#ok<AGROW>
  ANNUAL=[ANNUAL;table(string(SYSTEMS{si}),YEARS(iy),y(iy),q(iy),...
   u(iy),v(iy),a(iy),cen(iy),pk(iy),late(iy),...
   'VariableNames',{'System','Year','SSS_Anomaly_PSU','Q_km3',...
   'WindU_mps','WindV_mps','AprilFWV_km3','TimingCentroid',...
   'MonthlyPeakShare','AugustShare'})]; %#ok<AGROW>
 end
 fprintf('%-24s N=%d, timing gain before %.3f, after %.3f\n',...
 SYSTEMS{si},n,GAIN_CENT_STATE(si,1),GAIN_CENT_STATE(si,2));
end
writetable(RESULT,fullfile(OUT,'figure6_model_scores.csv'));
writetable(GAIN,fullfile(OUT,'figure6_shape_state_gains.csv'));
writetable(PRED,fullfile(OUT,'figure6_year_predictions.csv'));
writetable(ANNUAL,fullfile(OUT,'figure6_annual_original.csv'));
assert(all(isfinite(GAIN_SHAPE(:))),'At least one system has insufficient model data');
expectedN=[12 13 14 14];
assert(isequal(N(:)',expectedN), ...
    'Figure 6 complete-case sample sizes differ from the Phase-3 audited values [12 13 14 14].');

% Attach the already completed Phase-3 conditional-randomization results.
% These diagnostics are reported in the statistics file/table; the original
% three-panel figure design is intentionally unchanged.
phase3RandomizationFile=fullfile(PHASE3_DIR,'tables','FIGURE6_RANDOMIZATION_TESTS.csv');
PHASE3_RANDOMIZATION=table();
if isfile(phase3RandomizationFile)
    P3=readtable(phase3RandomizationFile);
    keep=strcmp(string(P3.PermutationVariant),"TrendPreservingPrimary");
    P3=P3(keep,:);
    PHASE3_RANDOMIZATION=P3;
    writetable(P3,fullfile(OUT,'figure6_phase3_randomization_summary.csv'));
else
    warning('Phase-3 randomization summary not found; figure will be generated without the companion p-value table.');
end

% Compare the newly recalculated four principal LOYO models with Phase 3.
% This is a verification output only and does not affect plotting.
MODEL_CHECK=table('Size',[0 5], ...
    'VariableTypes',{'string','string','double','double','double'}, ...
    'VariableNames',{'System','Model','Recalculated_CV_R2','Phase3_CV_R2','Difference'});
phase3PerformanceFile=fullfile(PHASE3_DIR,'tables','FIGURE6_MODEL_PERFORMANCE.csv');
if isfile(phase3PerformanceFile)
    P3M=readtable(phase3PerformanceFile);
    p3names=["QWind","QWindCentroid","QWindApril","QWindAprilCentroid"];
    localIdx=[1 2 6 7];
    for si=1:NS
        for kk=1:numel(p3names)
            row=find(string(P3M.System)==string(SYSTEMS{si}) & ...
                string(P3M.Model)==p3names(kk) & ...
                string(P3M.TOPAZ_Method)=="fixed_z_linear_bottom_extrapolation",1);
            if isempty(row),continue;end
            diffR2=R2(si,localIdx(kk))-P3M.CV_R2(row);
            MODEL_CHECK=[MODEL_CHECK;table(string(SYSTEMS{si}),p3names(kk), ...
                R2(si,localIdx(kk)),P3M.CV_R2(row),diffR2, ...
                'VariableNames',{'System','Model','Recalculated_CV_R2', ...
                'Phase3_CV_R2','Difference'})]; %#ok<AGROW>
        end
    end
    if ~isempty(MODEL_CHECK)
        writetable(MODEL_CHECK,fullfile(OUT,'figure6_phase3_model_reconciliation.csv'));
        maxDiff=max(abs(MODEL_CHECK.Difference));
        fprintf('Phase-3 LOYO reconciliation: maximum absolute CV-R2 difference = %.3g\n',maxDiff);
        if maxDiff>1e-5
            warning('Recalculated Figure 6 LOYO scores differ from Phase 3; inspect figure6_phase3_model_reconciliation.csv.');
        end
    end
end

% Save a concise audit trail for the Figure 6 calculations.
fid=fopen(fullfile(OUT,'figure6_statistics.txt'),'w');
assert(fid>=0,'Cannot write Figure 6 statistics.');
fprintf(fid,'River source: unified daily discharge.mat (Phase-2 audited source).\n');
fprintf(fid,'Daily Q policy: finite nonnegative values retained; A/P/blank flags are not exclusion filters.\n');
fprintf(fid,'Monthly Q = sum(daily Q)*86400/1e9 km3; no interpolation or coverage rescaling.\n');
fprintf(fid,'May-Aug annual Q requires 100%% daily coverage in each of the four months.\n');
fprintf(fid,'TOPAZ primary April FWV: fixed-Z linear bottom extrapolation.\n');
fprintf(fid,'TOPAZ mask: common cells valid in all 84 months under both linear and constant bottom closures.\n');
fprintf(fid,'TOPAZ reference salinity %.2f; integration cap %.1f m; bathymetry %.1f-%.1f m; radius %.0f km.\n', ...
    TOPAZ_SREF,TOPAZ_ZMAX,TOPAZ_BATH_MIN,TOPAZ_BATH_MAX,RADIUS_KM);
fprintf(fid,'LOYO ridge lambda = %.2f; standardization and coefficients estimated within each training fold.\n',RIDGE_LAMBDA);
fprintf(fid,'All models within each system use the same complete-case annual sample.\n');
for s=1:NS
    fprintf(fid,'%s: N=%d; centroid gain before April=%+.6f; given April=%+.6f; CV R2 Q+wind=%.6f; Q+wind+centroid=%.6f; Q+wind+April=%.6f; joint=%.6f.\n', ...
        SYSTEMS{s},N(s),GAIN_CENT_STATE(s,1),GAIN_CENT_STATE(s,2), ...
        R2(s,1),R2(s,2),R2(s,6),R2(s,7));
end
if ~isempty(PHASE3_RANDOMIZATION)
    fprintf(fid,'Phase-3 trend-preserving conditional randomization (5,000 permutations):\n');
    for s=1:NS
        rr=find(string(PHASE3_RANDOMIZATION.System)==string(SYSTEMS{s}) & ...
            string(PHASE3_RANDOMIZATION.Increment)=="BeforeApril",1);
        if ~isempty(rr)
            fprintf(fid,'%s: one-sided p=%.5f; Holm p=%.5f; residual lag-1 r=%.3f.\n', ...
                SYSTEMS{s},PHASE3_RANDOMIZATION.EmpiricalP_OneSided(rr), ...
                PHASE3_RANDOMIZATION.HolmP_FourSystems(rr), ...
                PHASE3_RANDOMIZATION.ResidualLag1R(rr)); % exact column name in FIGURE6_RANDOMIZATION_TESTS.csv
        end
    end
    fprintf(fid,'Permutation inference requires exchangeability of residualized centroid values; Kolyma residual lag-1 dependence warrants caution.\n');
end
fprintf(fid,'Incremental predictive gains are statistical prediction comparisons, not causal or mechanistic effects.\n');
fclose(fid);

%% 6. Table 1: directional association, adjusted effects, and predictive gain
% Same complete-case years as LOYO model comparisons. Response is September SSS anomaly.
% OLS coefficients are standardized; p values are two-sided and unadjusted.
T1=table();
for si=1:NS
    y=SSS(:,si); q=Q(:,si); u=WU(:,si); v=WV(:,si);
    a=FWV_Apr(:,si); h=double(SHAPE(:,:,si));
    cen=sum(h.*repmat(1:4,NY,1),2);
    ids=find(isfinite(y)&isfinite(q)&isfinite(u)&isfinite(v)&isfinite(a)&isfinite(cen));
    n=numel(ids);
    if n<6, continue; end
    [rPear,pPear]=pearsonStats(cen(ids),y(ids));
    [b0,lo0,hi0,p0]=standardizedOLS([q(ids),u(ids),v(ids),cen(ids)],y(ids),4);
    [b1,lo1,hi1,p1]=standardizedOLS([q(ids),u(ids),v(ids),a(ids),cen(ids)],y(ids),5);
    T1=[T1;table(string(SYSTEMS{si}),n,rPear,pPear,b0,lo0,hi0,p0,b1,lo1,hi1,p1, ...
        R2(si,1),R2(si,2),GAIN_CENT_STATE(si,1),R2(si,6),R2(si,7),GAIN_CENT_STATE(si,2), ...
        'VariableNames',{'System','N','PearsonR_Timing_SSSAnomaly','PearsonP_Unadjusted', ...
        'Beta_Timing_AdjustedQWind','Beta95CI_Lower_QWind','Beta95CI_Upper_QWind','BetaP_Unadjusted_QWind', ...
        'Beta_Timing_AdjustedQWindAprilFWV','Beta95CI_Lower_QWindAprilFWV','Beta95CI_Upper_QWindAprilFWV','BetaP_Unadjusted_QWindAprilFWV', ...
        'LOYO_R2_QWind','LOYO_R2_QWindTiming','Gain_TimingBeforeAprilFWV', ...
        'LOYO_R2_QWindAprilFWV','LOYO_R2_QWindAprilFWVTiming','Gain_TimingAfterAprilFWV'})]; %#ok<AGROW>
end
% Detailed statistical diagnostics go to the Supplementary Information.
writetable(T1,fullfile(OUT,'TableS2_HydrographTiming_SSSAnomaly_Detailed.csv'));

% Main-text Table 1 keeps only the key association and predictive metrics.
T1main=T1(:,{'System','N','PearsonR_Timing_SSSAnomaly','PearsonP_Unadjusted', ...
    'Beta_Timing_AdjustedQWind','Beta95CI_Lower_QWind','Beta95CI_Upper_QWind', ...
    'BetaP_Unadjusted_QWind','Gain_TimingBeforeAprilFWV','Gain_TimingAfterAprilFWV'});
T1main.Properties.VariableNames={'RiverShelfSystem','N','Pearson_r','Pearson_p', ...
    'StdBeta_QWind','Beta95CI_Lower','Beta95CI_Upper','Beta_p', ...
    'Delta_LOYO_R2_without_AprilFWV','Delta_LOYO_R2_with_AprilFWV'};
writetable(T1main,fullfile(OUT,'Table1_HydrographTiming_SSSAnomaly.csv'));
disp('Main-text Table 1: timing–SSS anomaly associations and predictive gains');
disp(T1main);
%% 7. The Cryosphere-style three-panel statistical figure
% Full-width page figure; all analyses and calculated values remain unchanged.
INK=[40 51 60]/255;GRAY=[114 127 136]/255;
fig=figure('Color','w','Renderer','painters','Units','centimeters',...
 'Position',[2 2 17.8 14.8]);
axA=axes('Parent',fig,'Position',[.080 .605 .395 .285]);
axB=axes('Parent',fig,'Position',[.658 .605 .300 .285]);
axC=axes('Parent',fig,'Position',[.105 .25 .800 .275]);
% (a) four shape metrics on same years; numerical gain annotations
imagesc(axA,GAIN_SHAPE,[-.55 .55]);colormap(axA,divergingLocal(257));
set(axA,'YDir','normal','XTick',1:4,'XTickLabel',...
 {'Centroid','Peak share','August share','PC1'},...
 'YTick',1:4,'YTickLabel',SHORT,'TickLength',[0 0]);
xtickangle(axA,23);styleFig5(axA,INK);
for si=1:4
 for j=1:4
  text(axA,j,si,sprintf('%+.2f',GAIN_SHAPE(si,j)),...
   'FontSize',7.4,'HorizontalAlignment','center','Color',INK);
 end
end
p=axA.Position;c=colorbar(axA,'eastoutside');axA.Position=p;
c.Label.String='Gain in LOYO-CV R²';c.Label.FontName='Arial'; ...
 c.Label.FontSize=7.5;c.FontName='Arial';c.FontSize=7.2;
% (b) timing gain before and after April freshwater-storage control
hold(axB,'on');x=1:4;
for si=1:4
 plot(axB,[x(si)-.13 x(si)+.13],GAIN_CENT_STATE(si,:),'-',...
  'Color',[.73 .76 .78],'LineWidth',1.5,'HandleVisibility','off');
end
hb=plot(axB,x-.13,GAIN_CENT_STATE(:,1),'o',...
 'MarkerFaceColor',[48 107 149]/255,'MarkerEdgeColor','w',...
 'MarkerSize',6.2,'LineStyle','none');
ha=plot(axB,x+.13,GAIN_CENT_STATE(:,2),'s',...
 'MarkerFaceColor',[200 113 76]/255,'MarkerEdgeColor','w',...
 'MarkerSize',6.2,'LineStyle','none');
% Compact numerical labels show the timing gain before/after adding April FWV.
for si=1:NS
    yBefore=GAIN_CENT_STATE(si,1);
    yAfter=GAIN_CENT_STATE(si,2);
    text(axB,x(si)-.17,yBefore+0.035,sprintf('%+.2f',yBefore), ...
        'FontName','Arial','FontSize',7.2,'Color',[48 107 149]/255, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','Clipping','on');
    text(axB,x(si)+.17,yAfter-0.035,sprintf('%+.2f',yAfter), ...
        'FontName','Arial','FontSize',7.2,'Color',[200 113 76]/255, ...
        'HorizontalAlignment','center','VerticalAlignment','top','Clipping','on');
end
yline(axB,0,':','Color',GRAY,'HandleVisibility','off');
set(axB,'XTick',1:4,'XTickLabel',SHORT,'XLim',[.5 4.5],'YLim',[-0.16 0.56]);
ylabel(axB,'Timing gain in LOYO-CV R²','FontName','Arial','FontSize',7.8);
styleFig5(axB,INK);
legend(axB,[hb ha],{'Without April FWV','With April FWV'},...
  'Box','off','Location','southwest','FontName','Arial','FontSize',7.0);
% (c) absolute predictive skill - all four mutually comparable models
mSel=[1 2 6 7];offsets=[-.24 -.08 .08 .24];
C=[85 105 123;48 107 149;100 150 135;200 113 76]/255;
modelMarkers={'o','s','^','d'};
hold(axC,'on');hh=gobjects(1,4);
for k=1:4
 hh(k)=plot(axC,(1:4)+offsets(k),R2(:,mSel(k)),...
 'LineStyle','none','Marker',modelMarkers{k},...
 'Color',C(k,:),'MarkerFaceColor',C(k,:),...
 'MarkerSize',5.4);
end
for si=1:4
 plot(axC,si+[-.27 .27],[0 0],'Color',[.72 .75 .77],...
  'LineWidth',.5,'HandleVisibility','off');
end
yline(axC,0,':','Color',GRAY,'HandleVisibility','off');
set(axC,'XTick',1:4,'XTickLabel',SHORT,'XLim',[.5 4.5]);
ylabel(axC,'Absolute LOYO-CV R²','FontName','Arial','FontSize',7.8);
styleFig5(axC,INK);
legend(axC,hh,{'Q + wind','+ timing','+ April FWV','+ both'},...
 'Location','southeast','Orientation','horizontal','NumColumns',4,...
 'Box','off','FontName','Arial','FontSize',7.2);
for k=1:3
 ax=[axA axB axC];
 text(ax(k),0,1.035,sprintf('(%c)',char('a'+k-1)),...
 'Units','normalized','FontName','Arial','FontSize',10.5, ...
 'FontWeight','bold','Clipping','off');
end
drawnow;
exportgraphics(fig,fullfile(OUT,'figure6_ShapeAndInitial.png'),...
 'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,fullfile(OUT,'figure6_ShapeAndInitial.pdf'),...
 'ContentType','vector','BackgroundColor','white');
savefig(fig,fullfile(OUT,'figure6_ShapeAndInitial.fig'));
%% ========================================================================
% LOCAL FUNCTIONS - standalone, no external .m dependencies
%% ========================================================================
function v=originalRiverVolume(D,yy,months,rivers)
    v=nan(numel(months),1);
    k=find(double(D.years(:))==yy,1);
    if isempty(k),return;end
    x=reshape(double(D.monthly_volume_km3(k,months,rivers)),numel(months),[]);
    c=reshape(double(D.monthly_coverage(k,months,rivers)),numel(months),[]);
    if all(isfinite(x(:)))&&all(x(:)>=0)&& ...
       all(isfinite(c(:)))&&all(c(:)>=1-1e-6)
        v=sum(x,2);
    end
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

function pred=ridgePredict(X,y,xt,lambda)
    mu=mean(X,1);sd=std(X,0,1);sd(sd<1e-12)=1;
    Z=(X-mu)./sd;zt=(xt-mu)./sd;
    beta=(Z'*Z+lambda*eye(size(Z,2)))\(Z'*(y-mean(y)));
    pred=mean(y)+zt*beta;
end
function ci=bootMeanCI(d,B)
    d=double(d(:));n=numel(d);
    means=nan(B,1);
    for ib=1:B
        k=randi(n,n,1);
        means(ib)=mean(d(k));
    end
    means=sort(means);
    lo=max(1,ceil(.025*B));hi=min(B,ceil(.975*B));
    ci=[means(lo) means(hi)];
end

function [r,p]=pearsonStats(x,y)
    x=double(x(:));y=double(y(:));
    ok=isfinite(x)&isfinite(y);x=x(ok);y=y(ok);n=numel(x);
    if n<4 || std(x)==0 || std(y)==0
        r=NaN;p=NaN;return;
    end
    C=corrcoef(x,y);r=C(1,2);
    t2=r^2*(n-2)/max(eps,1-r^2);
    p=betainc((n-2)/(n-2+t2),(n-2)/2,0.5);
end

function [beta,lo,hi,p]=standardizedOLS(X,y,targetCol)
    X=double(X);y=double(y(:));
    ok=all(isfinite(X),2)&isfinite(y);X=X(ok,:);y=y(ok);
    n=numel(y);k=size(X,2);
    if n<=k+1 || std(y)==0 || any(std(X,0,1)<1e-12)
        beta=NaN;lo=NaN;hi=NaN;p=NaN;return;
    end
    sx=std(X,0,1);sy=std(y,0,1);
    Z=(X-mean(X,1))./sx;zy=(y-mean(y))./sy;
    Xd=[ones(n,1),Z];
    b=Xd\zy;
    resid=zy-Xd*b;df=n-size(Xd,2);
    mse=sum(resid.^2)/df;
    covb=mse*pinv(Xd'*Xd);
    se=sqrt(max(0,covb(targetCol+1,targetCol+1)));
    beta=b(targetCol+1);
    if se<=0
        lo=NaN;hi=NaN;p=NaN;return;
    end
    tstat=beta/se;
    p=betainc(df/(df+tstat^2),df/2,0.5);
    tcrit=tinv(0.975,df);
    lo=beta-tcrit*se;hi=beta+tcrit*se;
end

function cm=divergingLocal(n)
  b=[53 106 155]/255;w=[.98 .98 .97];r=[190 100 78]/255;
  cm=interp1([1 (n+1)/2 n],[b;w;r],(1:n)');
end

function [ex,nxhat,ey,nyhat]=gridUnitVectors(lon,lat)
    [nx,ny]=size(lon);
    assert(nx>=3&&ny>=3,'TOPAZ crop too small to rotate native velocities');
    dxLon=mod(lon(2:end,:)-lon(1:end-1,:)+180,360)-180;
    dxLat=lat(2:end,:)-lat(1:end-1,:);
    xE=[cosd((lat(2:end,:)+lat(1:end-1,:))/2).*dxLon;...
        cosd(lat(end,:)).*dxLon(end,:)];
    xN=[dxLat;dxLat(end,:)];
    dyLon=mod(lon(:,2:end)-lon(:,1:end-1)+180,360)-180;
    dyLat=lat(:,2:end)-lat(:,1:end-1);
    yE=[cosd((lat(:,2:end)+lat(:,1:end-1))/2).*dyLon,...
        cosd(lat(:,end)).*dyLon(:,end)];
    yN=[dyLat,dyLat(:,end)];
    sx=hypot(xE,xN);sy=hypot(yE,yN);
    ex=xE./sx;nxhat=xN./sx;
    ey=yE./sy;nyhat=yN./sy;
end
function [east,north]=radialUnit(lon,lat,lon0,lat0)
    dl=mod(lon-lon0+180,360)-180;
    east=cosd(lat).*sind(dl);
    north=cosd(lat0).*sind(lat)-sind(lat0).*cosd(lat).*cosd(dl);
    rr=hypot(east,north);
    east=east./rr;north=north./rr;
    east(rr<1e-10)=NaN;north(rr<1e-10)=NaN;
end

function styleFig5(ax,ink)
set(ax,'FontName','Arial','FontSize',7.8,'LineWidth',.75, ...
  'TickDir','out','Box','off','XColor',ink,'YColor',ink);
end
