%% FIGURE 11 | SPATIAL FWC AND SEPTEMBER SSS RESPONSES
% ========================================================================
% Standalone raw-data analysis: original ArcticGRO + TOPAZ4B + ESA CCI SSS
% v5.5. No precomputed CSV/MAT input and no companion MATLAB scripts.
%
% Kolyma-East Siberian: all 9 audited Q-matched pairs, oriented as the
% later-Timing year minus the earlier-Timing year.
% (a) April-referenced August FWC-change contrast (0-50 m)
% (b) September FWC contrast (0-50 m)
% (c) September SSS contrast (ESA CCI)
%
% Lena-Laptev: all 18 audited Q-matched pairs, oriented as the higher-April
% regional FWV year minus the lower-April FWV year.
% (d) April FWC contrast (0-50 m)
% (e) September FWC contrast (0-50 m)
% (f) September SSS contrast (ESA CCI)
%
% FWC maps use the fixed 84-month common TOPAZ footprint. SSS uses the
% established Section 4.1 QC: sss_qc=0, isc_qc=0, lsc_qc=0, 0<=SSS<=45;
% stable pixels valid in >=60% of years; annual >=12 pixels and >=45%
% coverage; >=12 common pixels per pair; >=3 valid pairwise contrasts
% per mapped pixel. All eligible pairs are retained.
%
% Output: one 600-dpi PNG. No CSV/XLSX/PDF/FIG outputs.
% M_Map is required for map projections. MATLAB R2020b+.
%% ========================================================================
clear; clc; close all;

%% 1. PATHS AND SETTINGS
cfg = openresearch_config();
TOPAZ_DIR = cfg.topazDir;
RIVER_FILE = cfg.dailyDischargeMat;
ESA_DIR = cfg.esaDir;
OUT_DIR = cfg.processedOutputRoot;
previewDir = getenv('RIVER_PP_PNG_DIR');
if ~isempty(previewDir), OUT_DIR = previewDir; end
if ~isfolder(OUT_DIR), mkdir(OUT_DIR); end

assert(isfolder(TOPAZ_DIR),'TOPAZ4B directory not found: %s',TOPAZ_DIR);
assert(isfile(RIVER_FILE),'ArcticGRO daily discharge file not found: %s',RIVER_FILE);
assert(isfolder(ESA_DIR),'ESA CCI directory not found: %s',ESA_DIR);
assert(exist('m_proj','file')==2 && exist('m_coast','file')==2 && ...
       exist('m_ll2xy','file')==2,'M_Map is required for Figure 10.');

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

ESA_VERSION = 'fv5.5';
SSS_STABLE_FRACTION = 0.60;
SSS_MIN_PIXELS = 12;
SSS_MIN_COVERAGE = 0.45;
SSS_MIN_PAIR_PIXELS = 12;
SSS_MIN_COMPOSITE_PAIRS_PER_PIXEL = 3;

fprintf('\n============================================================\n');
fprintf('FIGURE 11 | RAW-DATA SPATIAL FWC AND SSS RESPONSE\n');
fprintf('Years %d-%d | fixed Table A1 pairs | raw TOPAZ4B + ESA CCI\n',YEARS(1),YEARS(end));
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

%% 8. READ ORIGINAL ESA CCI SEPTEMBER SSS FOR KOLYMA AND LENA
% Only the two systems selected a priori from Section 4.4 are mapped here:
% Kolyma for the largest timing-related gain; Lena for the largest April-FWV gain.
KOLYMA_SYS=2; LENA_SYS=3;
MOUTH_SSS_LON=[160 130];
MOUTH_SSS_LAT=[70 72];

samplePattern=sprintf('*-%04d0915-%s.nc',YEARS(1),ESA_VERSION);
ff=dir(fullfile(ESA_DIR,sprintf('%04d',YEARS(1)),samplePattern));
assert(numel(ff)==1,'ESA CCI sample file missing/ambiguous: %s',samplePattern);
sampleFile=fullfile(ff(1).folder,ff(1).name);
sssLonAll=double(ncread(sampleFile,'lon'));
sssLatAll=double(ncread(sampleFile,'lat'));
assert(isequal(size(sssLonAll),size(sssLatAll)),'ESA CCI lon/lat size mismatch.');
[nxSSS,nySSS]=size(sssLonAll);
ROI_SSS=false(nxSSS,nySSS,2);
ROI_SSS(:,:,1)=geoRadius_RAW(sssLonAll,sssLatAll,MOUTH_SSS_LON(1),MOUTH_SSS_LAT(1),RADIUS_KM);
ROI_SSS(:,:,2)=geoRadius_RAW(sssLonAll,sssLatAll,MOUTH_SSS_LON(2),MOUTH_SSS_LAT(2),RADIUS_KM);
idsSSS=find(any(ROI_SSS,3)&isfinite(sssLonAll)&isfinite(sssLatAll));
SSS_LON=sssLonAll(idsSSS); SSS_LAT=sssLatAll(idsSSS);
SSS_ROI=false(numel(idsSSS),2);
for ss=1:2
    tmp=ROI_SSS(:,:,ss); SSS_ROI(:,ss)=tmp(idsSSS);
end
SSS_RAW=nan(numel(idsSSS),NY,'single');

fprintf('\nREADING ORIGINAL ESA CCI %s SEPTEMBER SSS\n',ESA_VERSION);
for iy=1:NY
    yr=YEARS(iy);
    pat=sprintf('*-%04d0915-%s.nc',yr,ESA_VERSION);
    files=dir(fullfile(ESA_DIR,sprintf('%04d',yr),pat));
    if numel(files)~=1
        warning('ESA CCI September %d file missing/ambiguous; SSS remains NaN.',yr);
        continue;
    end
    fn=fullfile(files(1).folder,files(1).name);
    try
        tv=double(ncread(fn,'time'));
        fileDate=datetime(1970,1,1)+days(tv(1));
        assert(year(fileDate)==yr&&month(fileDate)==9,'ESA CCI time mismatch in %s.',fn);
        z=reshape(double(ncread(fn,'sss')),nxSSS,nySSS);
        q1=reshape(double(ncread(fn,'sss_qc')),nxSSS,nySSS);
        q2=reshape(double(ncread(fn,'isc_qc')),nxSSS,nySSS);
        q3=reshape(double(ncread(fn,'lsc_qc')),nxSSS,nySSS);
        valid=isfinite(z)&z>=0&z<=45&q1==0&q2==0&q3==0;
        v=z(idsSSS); v(~valid(idsSSS))=NaN;
        SSS_RAW(:,iy)=single(v);
        fprintf('  %04d: %d valid pixels in union ROI\n',yr,nnz(isfinite(v)));
    catch ME
        warning('ESA CCI September %d read failed: %s',yr,ME.message);
    end
end

% Stable reference pixels and annual QC are calculated separately for Kolyma and Lena.
SSS_REF=false(numel(idsSSS),2);
SSS_ANNUAL_OK=false(NY,2);
SSS_ANNUAL_N=zeros(NY,2);
SSS_REF_N=zeros(1,2);
for ss=1:2
    SSS_REF(:,ss)=SSS_ROI(:,ss)&sum(isfinite(SSS_RAW),2)>=ceil(SSS_STABLE_FRACTION*NY);
    nRef=nnz(SSS_REF(:,ss)); SSS_REF_N(ss)=nRef;
    assert(nRef>=SSS_MIN_PIXELS,'Too few stable ESA CCI reference pixels for SSS system %d.',ss);
    for iy=1:NY
        nValid=nnz(SSS_REF(:,ss)&isfinite(SSS_RAW(:,iy)));
        SSS_ANNUAL_N(iy,ss)=nValid;
        coverage=nValid/max(nRef,1);
        SSS_ANNUAL_OK(iy,ss)=nValid>=SSS_MIN_PIXELS&&coverage>=SSS_MIN_COVERAGE;
    end
end

%% 9. BUILD SPATIAL PAIR COMPOSITES FOR KOLYMA (TIMING) AND LENA (APRIL STATE)
% FWC maps are based on all Q-matched pairs in the selected system.
% SSS maps use the subset that passes the established September SSS QC.

% Kolyma: orient every pair as later-Timing year minus earlier-Timing year.
P_K=PAIR{KOLYMA_SYS}; nK=size(P_K,1);
K_AUGCHANGE=nan(numel(FWC_MAP{KOLYMA_SYS}.lon),nK);
K_SEP_FWC=nan(numel(FWC_MAP{KOLYMA_SYS}.lon),nK);
K_SSS_DIFF=nan(numel(idsSSS),nK);
K_ORIENT=nan(nK,4); % earlier calendar year, later calendar year, timing-early year, timing-late year
nK_SSS=0;
for k=1:nK
    y1=P_K(k,1); y2=P_K(k,2);
    i1=find(YEARS==y1,1); i2=find(YEARS==y2,1);
    t1=Q_CENTROID(i1,KOLYMA_SYS); t2=Q_CENTROID(i2,KOLYMA_SYS);
    if t2>t1
        iEarly=i1; iLate=i2;
    elseif t1>t2
        iEarly=i2; iLate=i1;
    else
        iEarly=i1; iLate=i2; % deterministic chronological tie rule
    end
    K_ORIENT(k,:)=[y1 y2 YEARS(iEarly) YEARS(iLate)];
    A=FWC_MAP{KOLYMA_SYS}.april; U=FWC_MAP{KOLYMA_SYS}.august; Z=FWC_MAP{KOLYMA_SYS}.september;
    K_AUGCHANGE(:,k)=(U(:,iLate)-A(:,iLate))-(U(:,iEarly)-A(:,iEarly));
    K_SEP_FWC(:,k)=Z(:,iLate)-Z(:,iEarly);

    ss1=SSS_RAW(:,iEarly); ss2=SSS_RAW(:,iLate);
    ok1=SSS_ANNUAL_OK(iEarly,1); ok2=SSS_ANNUAL_OK(iLate,1);
    common=SSS_REF(:,1)&isfinite(ss1)&isfinite(ss2);
    if ok1&&ok2&&nnz(common)>=SSS_MIN_PAIR_PIXELS
        K_SSS_DIFF(common,k)=ss2(common)-ss1(common);
        nK_SSS=nK_SSS+1;
    end
end

% Lena: orient every pair as higher-April-regional-FWV year minus lower-April year.
P_L=PAIR{LENA_SYS}; nL=size(P_L,1);
L_APR_FWC=nan(numel(FWC_MAP{LENA_SYS}.lon),nL);
L_SEP_FWC=nan(numel(FWC_MAP{LENA_SYS}.lon),nL);
L_SSS_DIFF=nan(numel(idsSSS),nL);
L_ORIENT=nan(nL,4); % earlier calendar year, later calendar year, low-April year, high-April year
nL_SSS=0;
for k=1:nL
    y1=P_L(k,1); y2=P_L(k,2);
    i1=find(YEARS==y1,1); i2=find(YEARS==y2,1);
    a1=FWV_ANNUAL(i1,1,LENA_SYS); a2=FWV_ANNUAL(i2,1,LENA_SYS);
    if a2>a1
        iLow=i1; iHigh=i2;
    elseif a1>a2
        iLow=i2; iHigh=i1;
    else
        iLow=i1; iHigh=i2; % deterministic chronological tie rule
    end
    L_ORIENT(k,:)=[y1 y2 YEARS(iLow) YEARS(iHigh)];
    A=FWC_MAP{LENA_SYS}.april; Z=FWC_MAP{LENA_SYS}.september;
    L_APR_FWC(:,k)=A(:,iHigh)-A(:,iLow);
    L_SEP_FWC(:,k)=Z(:,iHigh)-Z(:,iLow);

    ss1=SSS_RAW(:,iLow); ss2=SSS_RAW(:,iHigh);
    ok1=SSS_ANNUAL_OK(iLow,2); ok2=SSS_ANNUAL_OK(iHigh,2);
    common=SSS_REF(:,2)&isfinite(ss1)&isfinite(ss2);
    if ok1&&ok2&&nnz(common)>=SSS_MIN_PAIR_PIXELS
        L_SSS_DIFF(common,k)=ss2(common)-ss1(common);
        nL_SSS=nL_SSS+1;
    end
end

% Median composites; SSS pixels require >=3 valid pairwise maps.
K_MAP_AUGCHANGE=median(K_AUGCHANGE,2,'omitnan');
K_MAP_SEP_FWC=median(K_SEP_FWC,2,'omitnan');
K_SSS_COUNT=sum(isfinite(K_SSS_DIFF),2);
K_MAP_SEP_SSS=median(K_SSS_DIFF,2,'omitnan');
K_MAP_SEP_SSS(K_SSS_COUNT<SSS_MIN_COMPOSITE_PAIRS_PER_PIXEL)=NaN;

L_MAP_APR_FWC=median(L_APR_FWC,2,'omitnan');
L_MAP_SEP_FWC=median(L_SEP_FWC,2,'omitnan');
L_SSS_COUNT=sum(isfinite(L_SSS_DIFF),2);
L_MAP_SEP_SSS=median(L_SSS_DIFF,2,'omitnan');
L_MAP_SEP_SSS(L_SSS_COUNT<SSS_MIN_COMPOSITE_PAIRS_PER_PIXEL)=NaN;

fprintf('\nSPATIAL COMPOSITE AUDIT\n');
fprintf('Kolyma: %d/%d Q-matched pairs used for FWC; %d pass September SSS pair QC.\n', ...
    nK,nK,nK_SSS);
fprintf('Lena:   %d/%d Q-matched pairs used for FWC; %d pass September SSS pair QC.\n', ...
    nL,nL,nL_SSS);
fprintf('SSS composite pixels require at least %d pairwise contrasts per cell.\n', ...
    SSS_MIN_COMPOSITE_PAIRS_PER_PIXEL);

%% 10. FIGURE 11 | SPATIAL EXPRESSION IN KOLYMA AND LENA
FWC_ALL=[K_MAP_AUGCHANGE(:);K_MAP_SEP_FWC(:);L_MAP_APR_FWC(:);L_MAP_SEP_FWC(:)];
FWC_ALL=FWC_ALL(isfinite(FWC_ALL));
SSS_ALL=[K_MAP_SEP_SSS(:);L_MAP_SEP_SSS(:)];
SSS_ALL=SSS_ALL(isfinite(SSS_ALL));
assert(~isempty(FWC_ALL),'No finite FWC pair-composite values for Figure 10.');
assert(~isempty(SSS_ALL),'No finite SSS pair-composite values for Figure 10.');
FWC_LIM=max(0.1,ceil(max(abs(FWC_ALL))*10)/10);
SSS_LIM=max(0.5,ceil(max(abs(SSS_ALL))*2)/2);

canvas = [21.5 15.0];
fig10=figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[1 1 canvas],'InvertHardcopy','off');
mapWidth = .251;
mapHeight = mapWidth*canvas(1)/canvas(2);
colX = [.115 .401 .687];
rowY = [.544 .119];
lonLim = {[147 174],[113 146]};
latLim = {[65 76],[68 78]};
mouthLon = [160 130];
mouthLat = [70 72];
fwc = {FWC_MAP{KOLYMA_SYS}, FWC_MAP{LENA_SYS}};
fields = {K_MAP_AUGCHANGE,K_MAP_SEP_FWC,K_MAP_SEP_SSS; ...
          L_MAP_APR_FWC,L_MAP_SEP_FWC,L_MAP_SEP_SSS};
panelTitles = {'Aug FWC change from Apr','Sep FWC','Sep SSS'; ...
               'Apr FWC','Sep FWC','Sep SSS'};
systems = {'Kolyma–East Siberian','Lena–Laptev'};
orientation = {'Later − earlier timing','Higher − lower April FWV'};
cmap = blueWhiteOrange_RAW(257);
maps = gobjects(2,3);
context = loadPPBasinContext();

for row = 1:2
    for col = 1:3
        pos = [colX(col) rowY(row) mapWidth mapHeight];
        maps(row,col) = axes('Parent',fig10,'Position',pos);
        field = fields{row,col};
        if col==3
            use = SSS_ROI(:,row)&isfinite(field);
            lon = SSS_LON(use); lat = SSS_LAT(use); field = field(use);
            lim = SSS_LIM;
        else
            lon = fwc{row}.lon; lat = fwc{row}.lat;
            lim = FWC_LIM;
        end
        label = sprintf('(%c) %s',char('a'+3*(row-1)+col-1),panelTitles{row,col});
        drawPairMap_RAW(maps(row,col),lon,lat,field,label,lonLim{row},latLim{row}, ...
            mouthLon(row),mouthLat(row),RADIUS_KM,lim,cmap,OCEAN,LAND,COAST,INK,col==1,context(row));
    end
end

labelAx = axes('Parent',fig10,'Position',[0 0 1 1], ...
    'Visible','off','XLim',[0 1],'YLim',[0 1]);
for row=1:2
    midY=rowY(row)+mapHeight/2;
    text(labelAx,.028,midY,systems{row},'Rotation',90, ...
        'HorizontalAlignment','center','FontName','Arial','FontSize',9.5, ...
        'FontWeight','bold','Color',INK);
    text(labelAx,.050,midY,orientation{row},'Rotation',90, ...
        'HorizontalAlignment','center','FontName','Arial','FontSize',7.1,'Color',MUTED);
end

cbFWC=colorbar(maps(2,1),'southoutside');
cbSSS=colorbar(maps(2,3),'southoutside');
cbFWC.Position=[colX(1) .060 colX(2)+mapWidth-colX(1) .014];
cbSSS.Position=[colX(3) .060 mapWidth .014];
maps(2,1).Position=[colX(1) rowY(2) mapWidth mapHeight];
maps(2,3).Position=[colX(3) rowY(2) mapWidth mapHeight];
cbFWC.Label.String='FWC contrast (m)';
cbSSS.Label.String='SSS contrast (PSU)';
for cb=[cbFWC cbSSS]
    cb.FontName='Arial'; cb.FontSize=7.5; cb.Box='off';
    cb.Label.FontSize=8.3;
end

out10=fullfile(OUT_DIR,'Figure10_KolymaLena_InputReceiver_SpatialResponse.png');
drawnow;
exportOptions = {'Resolution',600,'BackgroundColor','white'};
if ~verLessThan('matlab','25.1')
    exportOptions = [exportOptions, {'Padding',45}];
end
exportgraphics(fig10,out10,exportOptions{:});

figureDataDir = fullfile(cfg.processedOutputRoot,'Figure10');
if ~isfolder(figureDataDir), mkdir(figureDataDir); end
savefig(fig10,fullfile(figureDataDir,'Figure10.fig'));


fprintf('\nFigure 10 saved: %s\n',out10);


fprintf('\nFIGURE 11 RAW-DATA ANALYSIS COMPLETE\n');
fprintf('All 61 fixed Table A1 pairs were reconstructed and checked against raw ArcticGRO Q.\n');
fprintf('Kolyma FWC pairs=%d; SSS-eligible pairs=%d.\n',nK,nK_SSS);
fprintf('Lena FWC pairs=%d; SSS-eligible pairs=%d.\n',nL,nL_SSS);
fprintf('Figure 10 saved: %s\n',out10);

%% ========================================================================
% LOCAL FUNCTIONS
%% ========================================================================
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
    b=[48 107 149]/255; w=[.985 .985 .98]; r=[200 113 76]/255;
    cm=interp1([1 (n+1)/2 n],[b;w;r],(1:n)','linear');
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
    mouthLon,mouthLat,radiusKm,cLim,cMap,ocean,land,coast,ink,showLatitude,context)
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
    xt=ceil(lonSq(1)/10)*10:10:floor(lonSq(2)/10)*10;
    yt=ceil(latSq(1)/3)*3:3:floor(latSq(2)/3)*3;
    if ~showLatitude, yt=[]; end
    m_grid('box','on','xtick',xt,'ytick',yt,'tickstyle','dd', ...
        'xaxisloc','bottom','yaxisloc','left','fontsize',7, ...
        'fontname','Arial','backgroundcolor',ocean, ...
        'color',[.39 .46 .51],'linestyle',':','linewidth',.4,'tickdir','out');
    m_coast('patch',land,'edgecolor',coast,'linewidth',.55);
    good=isfinite(lon)&isfinite(lat)&isfinite(val);
    if any(good)
        [xp,yp]=m_ll2xy(lon(good),lat(good));
        scatter(ax,xp,yp,9,val(good),'s','filled', ...
            'MarkerEdgeColor','none');
    end
    colormap(ax,cMap); caxis(ax,[-cLim cLim]);
    [ringLon,ringLat]=geodesicRing_RAW(mouthLon,mouthLat,radiusKm);
    m_line(ringLon,ringLat,'LineStyle','--','Color',[.27 .38 .48],'LineWidth',.9);
    m_plot(mouthLon,mouthLat,'^','MarkerSize',5.4, ...
        'MarkerFaceColor',[.76 .29 .22],'MarkerEdgeColor','w','LineWidth',.5);
    m_coast('line','Color',coast,'LineWidth',.55);
    boundary = context.Outline;
    m_line(boundary(1,:),boundary(2,:),'Color',[.55 .41 .32], ...
        'LineStyle','-.','LineWidth',.65,'Clipping','on');
    for k = 1:numel(context.Rivers)
        river = context.Rivers{k};
        m_line(river(1,:),river(2,:),'Color',[.17 .39 .54], ...
            'LineWidth',.82,'Clipping','on');
    end

    text(ax,0.5,1.025,panelTitle,'Units','normalized', ...
        'HorizontalAlignment','center','VerticalAlignment','bottom', ...
        'FontName','Arial','FontSize',8.2,'FontWeight','bold', ...
        'Color',ink,'Interpreter','none','Clipping','off');
    set(ax,'Box','on','LineWidth',.65,'Units','normalized','Position',panelPosition);
end
