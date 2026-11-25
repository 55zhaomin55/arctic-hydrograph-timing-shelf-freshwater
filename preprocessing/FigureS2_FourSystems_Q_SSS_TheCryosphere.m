%% ========================================================================
% SUPPLEMENTARY FIGURE S2 | RIVER INPUT AND SEPTEMBER SHELF SSS
% The Cryosphere publication-style update; calculations are unchanged.
% Four Arctic river-shelf systems, 2010-2023, one stand-alone script.
%
% Reads the unified daily ArcticGRO discharge.mat and ORIGINAL ESA CCI v5.5
% September monthly NetCDF files. Monthly volumes are derived directly from
% daily observations using the Phase-2 audited policy; no cached STEP/figure
% results or obsolete pre-aggregated discharge MAT are read.
%
% Matches the original fourbasin_pheno.m / main Figure 3 methods:
%   river May-Aug volume, ESA radius 450 km around mouth(s),
%   persistent 60%-of-years September pixel mask, >=12 usable pixels,
%   >=45% reference coverage, September pixelwise climatology anomalies.
%
% NOTE: This supplementary figure is a descriptive Q-SSS analysis,
% NOT a causal effect or an out-of-sample predictive test.
% ========================================================================
clear; clc; close all;

%% 1. Paths and fixed analysis definition
cfg = openresearch_config();
OUT=fullfile(cfg.processedOutputRoot,'Supplementary','FigureS2');
if ~isfolder(OUT), mkdir(OUT); end
RIVER=cfg.dailyDischargeMat;
ESA_DIR=cfg.esaDir;
assert(isfile(RIVER),'Unified daily discharge.mat not found: %s',RIVER);
assert(isfolder(ESA_DIR),'ESA CCI directory missing: %s',ESA_DIR);

YEARS=(2010:2023)'; NY=numel(YEARS);
RADIUS_KM=450;
STABLE_FRACTION=0.60;
MIN_VALID_PIXELS=12;
MIN_YEARLY_COVER=0.45;

SYSTEMS={'Mackenzie-Beaufort','Kolyma-East Siberian', ...
         'Lena-Laptev','Ob-Yenisei-Kara'};
DISPLAY_SYSTEMS={'Mackenzie–Beaufort','Kolyma–East Siberian', ...
                 'Lena–Laptev','Ob–Yenisei–Kara'};
RIVER_GROUPS={1,3,4,[5 6]};
MOUTH_LON=[-136.5,160,130,80,70];
MOUTH_LAT=[69.5,70,72,73,73];
COLORS=[48 107 149;200 113 76;100 150 135;151 128 171]/255;
INK=[39 49 57]/255;
MUTED=[101 111 120]/255;
GRID=[221 225 228]/255;

%% 2. Read unified daily ArcticGRO discharge.mat and derive monthly volumes
% Primary policy follows the Phase-2 audit:
% - retain all finite, nonnegative daily observations irrespective of A/P/blank flag;
% - do not interpolate missing days and do not rescale incomplete months;
% - monthly coverage = valid daily observations / calendar days;
% - use a May-August annual total only when all four months have 100% coverage.
% Flag codes are retained as provenance and are NOT used to filter the primary series.

D=load(RIVER,'date','discharge','river_names','flag_code','flag_legend', ...
    'discharge_units','data_period','study_period','source');
assert(isfield(D,'date') && isfield(D,'discharge'), ...
    'discharge.mat must contain date and discharge variables');

if isdatetime(D.date)
    dateDaily=D.date(:);
else
    dateDaily=datetime(double(D.date(:)),'ConvertFrom','datenum');
end
Qdaily=double(D.discharge);
assert(size(Qdaily,1)==numel(dateDaily) && size(Qdaily,2)==6, ...
    'Unexpected daily discharge dimensions; expected [daily records x 6 rivers].');
assert(all(~isnat(dateDaily)), 'Daily date vector contains invalid dates.');
assert(all(diff(dateDaily)>days(0)), ...
    'Daily dates are not strictly increasing or contain duplicates.');
if any(diff(dateDaily)~=days(1))
    warning(['Daily date sequence contains gaps. Monthly coverage will identify ' ...
        'incomplete months; no missing values will be imputed or rescaled.']);
end

if isfield(D,'river_names')
    actual=lower(strtrim(string(D.river_names(:))));
    expected=lower(["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"]);
    assert(isequal(actual,expected), ...
        'Unexpected river order in discharge.mat; check RIVER_GROUPS.');
end
if isfield(D,'flag_code')
    assert(isequal(size(D.flag_code),size(Qdaily)), ...
        'flag_code dimensions do not match daily discharge matrix.');
end

% Derive the complete monthly adapter in memory. This reproduces the
% Phase-2 calculation: sum finite, nonnegative daily Q * 86400 / 1e9.
ADAPTER_YEARS=(2010:2023)';
NAD=numel(ADAPTER_YEARS);
MONTHLY_VOLUME_KM3=nan(NAD,12,6);
MONTHLY_COVERAGE=nan(NAD,12,6);
MONTHLY_VALID_DAYS=zeros(NAD,12,6);
MONTHLY_CALENDAR_DAYS=zeros(NAD,12,6);

for iy=1:NAD
    yy=ADAPTER_YEARS(iy);
    for mm=1:12
        monthMask=year(dateDaily)==yy & month(dateDaily)==mm;
        nCalendar=datenum(yy,mm+1,1)-datenum(yy,mm,1);
        for rr=1:6
            valid=monthMask & isfinite(Qdaily(:,rr)) & Qdaily(:,rr)>=0;
            nValid=nnz(valid);
            MONTHLY_VALID_DAYS(iy,mm,rr)=nValid;
            MONTHLY_CALENDAR_DAYS(iy,mm,rr)=nCalendar;
            MONTHLY_COVERAGE(iy,mm,rr)=nValid/nCalendar;
            MONTHLY_VOLUME_KM3(iy,mm,rr)= ...
                sum(Qdaily(valid,rr))*86400/1e9;
        end
    end
end

% Report flag categories but do not use them to exclude observations.
if isfield(D,'flag_code')
    flagRows=table();
    FC=double(D.flag_code);
    for rr=1:6
        codes=unique(FC(:,rr));
        for kk=1:numel(codes)
            flagRows=[flagRows;table(string(D.river_names(rr)),codes(kk), ...
                nnz(FC(:,rr)==codes(kk)), ...
                nnz(FC(:,rr)==codes(kk) & isfinite(Qdaily(:,rr)) & Qdaily(:,rr)>=0), ...
                'VariableNames',{'River','FlagCode','RecordCount','FiniteNonnegativeQ'})]; %#ok<AGROW>
        end
    end
    writetable(flagRows,fullfile(OUT,'FigureS2_discharge_flag_counts.csv'));
end

% Aggregate the five rivers into the four river-shelf systems.
% Kara is the sum of Yenisei and Ob; Yukon is not part of this study.
Q=nan(NY,4);
for iy=1:NY
    row=find(ADAPTER_YEARS==YEARS(iy),1);
    if isempty(row),continue;end
    for ss=1:4
        v=reshape(MONTHLY_VOLUME_KM3(row,5:8,RIVER_GROUPS{ss}),4,[]);
        c=reshape(MONTHLY_COVERAGE(row,5:8,RIVER_GROUPS{ss}),4,[]);
        if all(isfinite(v(:))) && all(v(:)>=0) && ...
           all(isfinite(c(:))) && all(c(:)>=1-1e-12)
            Q(iy,ss)=sum(v(:));
        end
    end
end

% Save an auditable annual discharge table used by this figure.
QTABLE=table();
for ss=1:4
    QTABLE=[QTABLE;table(repmat(string(SYSTEMS{ss}),NY,1),YEARS, ...
        Q(:,ss),'VariableNames',{'System','Year','MayAugInput_km3'})]; %#ok<AGROW>
end
writetable(QTABLE,fullfile(OUT,'FigureS2_updated_discharge_annual.csv'));

fprintf('Unified discharge source: %s\n',RIVER);
fprintf('Primary discharge policy: all finite nonnegative observations; no imputation/rescaling.\n');
fprintf('Annual May-Aug totals require complete coverage in all four months.\n');
for ss=1:4
    fprintf('%s: complete Q years = %d/%d\n', ...
        SYSTEMS{ss},nnz(isfinite(Q(:,ss))),NY);
end

%% 3. ESA CCI September SSS: read every original yearly NetCDF
S=readOriginalSeptember(ESA_DIR,YEARS,MOUTH_LON,MOUTH_LAT,RADIUS_KM);
A=double(S.sss); % [unionPixels, year]
assert(size(A,2)==NY && size(S.roi,2)==4, ...
       'Unexpected ESA data array dimensions');

% September anomaly at each ESA pixel relative to 2010-2023 pixel climatology.
% This is DESCRIPTIVE (not cross-validated), as in original fourbasin_pheno.
CLIM=mean(A,2,'omitnan');
Y=nan(NY,4);
COVERAGE=nan(NY,4);
VALID_PIXELS=zeros(NY,4);
N_REFERENCE=zeros(1,4);
for s=1:4
    stableMask=S.roi(:,s) & ...
        sum(isfinite(A),2)>=ceil(STABLE_FRACTION*NY);
    N_REFERENCE(s)=nnz(stableMask);
    assert(N_REFERENCE(s)>=MIN_VALID_PIXELS, ...
        'Fewer than %d stable ESA pixels in %s',MIN_VALID_PIXELS,SYSTEMS{s});
    for iy=1:NY
        ok=stableMask & isfinite(A(:,iy)) & isfinite(CLIM);
        VALID_PIXELS(iy,s)=nnz(ok);
        COVERAGE(iy,s)=nnz(ok)/N_REFERENCE(s);
        if VALID_PIXELS(iy,s)>=MIN_VALID_PIXELS && ...
           COVERAGE(iy,s)>=MIN_YEARLY_COVER
            Y(iy,s)=mean(A(ok,iy)-CLIM(ok));
        end
    end
    fprintf('%s: stable pixels = %d, usable years = %d\n', ...
        SYSTEMS{s},N_REFERENCE(s),nnz(isfinite(Q(:,s))&isfinite(Y(:,s))));
end

%% 4. Descriptive statistics and full annual QC tables
STATS=table();
ANNUAL=table();
for s=1:4
    ok=isfinite(Q(:,s)) & isfinite(Y(:,s));
    n=nnz(ok); r=NaN; p=NaN;
    if n>=4 && std(Q(ok,s))>0 && std(Y(ok,s))>0
        CC=corrcoef(Q(ok,s),Y(ok,s));
        r=CC(1,2);
        tt=r*sqrt((n-2)/max(eps,1-r^2));
        p=betainc((n-2)/(n-2+tt^2),(n-2)/2,0.5);
    end
    STATS=[STATS;table(string(SYSTEMS{s}),n,r,p, ...
        N_REFERENCE(s),RADIUS_KM,STABLE_FRACTION,MIN_YEARLY_COVER, ...
        'VariableNames',{'System','N_Years','PearsonR','P_TwoSided_Uncorrected', ...
        'ReferencePixels','Radius_km','StableFraction','MinAnnualCoverage'})]; %#ok<AGROW>
    ANNUAL=[ANNUAL;table(repmat(string(SYSTEMS{s}),NY,1), ...
        YEARS,Q(:,s),Y(:,s),COVERAGE(:,s),VALID_PIXELS(:,s), ...
        repmat(N_REFERENCE(s),NY,1), ...
        'VariableNames',{'System','Year','MayAugInput_km3', ...
        'SeptemberSSSAnomaly_PSU','YearCoverage','ValidPixels', ...
        'ReferencePixels'})]; %#ok<AGROW>
end
writetable(STATS,fullfile(OUT,'FigureS2_Q_SSS_correlations.csv'));
writetable(ANNUAL,fullfile(OUT,'FigureS2_Q_SSS_annual_QC.csv'));
disp(STATS(:,{'System','N_Years','PearsonR'}));

%% 5. Publication figure: 2 x 2 scatter panels (NO repeated matched-pair panel)
% Final-size layout: 18 cm wide; Arial throughout; vector PDF and 600 dpi PNG.
fig=figure('Color','w','Renderer','painters', ...
    'Units','centimeters','Position',[2 2 18.0 13.0]);
POS=[.095 .565 .355 .325; ... % upper left
     .585 .565 .355 .325; ... % upper right
     .095 .115 .355 .325; ... % lower left
     .585 .115 .355 .325];  % lower right

for s=1:4
    ax=axes('Parent',fig,'Position',POS(s,:));
    hold(ax,'on');
    ok=isfinite(Q(:,s)) & isfinite(Y(:,s));
    x=Q(ok,s); y=Y(ok,s);
    scatter(ax,x,y,34,'o','filled', ...
        'MarkerFaceColor',COLORS(s,:), ...
        'MarkerEdgeColor','w','LineWidth',.45, ...
        'MarkerFaceAlpha',.87);

    if ~isempty(x)
        xpad=max(0.095*(max(x)-min(x)),1);
        ypad=max(0.16*(max(y)-min(y)),0.30);
        xlim(ax,[min(x)-xpad,max(x)+xpad]);
        ylim(ax,[min([y;0])-ypad,max([y;0])+ypad]);
    end
    % Zero anomaly and restrained grid lines.
    yy=yline(ax,0,':','Color',[.59 .65 .69],'LineWidth',.9);
    yy.HandleVisibility='off';
    set(ax,'FontName','Arial','FontSize',8.0,'LineWidth',.75, ...
        'TickDir','out','Box','off','GridColor',GRID, ...
        'GridAlpha',.35,'XColor',INK,'YColor',INK);
    grid(ax,'on');
    xlabel(ax,'May–August river input (km^3)','FontName','Arial','FontSize',8.2);
    ylabel(ax,'September SSS anomaly (PSU)','FontName','Arial','FontSize',8.2);
    text(ax,.00,1.055,sprintf('(%c) %s',char('a'+s-1),DISPLAY_SYSTEMS{s}), ...
        'Units','normalized','FontName','Arial','FontSize',9.2, ...
        'FontWeight','bold','Color',INK,'Clipping','off', ...
        'VerticalAlignment','bottom');
    % Add conventional significance stars for the two-sided Pearson test.
    % Stars use nominal (unadjusted) p-values; this is stated in the caption.
    pval=STATS.P_TwoSided_Uncorrected(s);
    if isnan(pval)
        sig='';
    elseif pval<0.001
        sig='***';
    elseif pval<0.01
        sig='**';
    elseif pval<0.05
        sig='*';
    else
        sig='';
    end
    text(ax,.38,.045,sprintf('n = %d   r = %+.2f%s', ...
        STATS.N_Years(s),STATS.PearsonR(s),sig), ...
        'Units','normalized','FontName','Arial','FontSize',8.0, ...
        'HorizontalAlignment','right','VerticalAlignment','bottom', ...
        'Color',MUTED,'BackgroundColor','w','Margin',1);
end

%% 6. Export: figure includes nominal significance stars
% Stars use two-sided Pearson p-values without multiple-comparison adjustment.
% PDF is vector and PNG is 600 dpi; MAT stores the newly derived data only.
drawnow;
exportgraphics(fig,fullfile(OUT,'FigureS2_Q_SSS.png'), ...
    'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,fullfile(OUT,'FigureS2_Q_SSS.pdf'), ...
    'ContentType','vector','BackgroundColor','white');
savefig(fig,fullfile(OUT,'FigureS2_Q_SSS.fig'));
save(fullfile(OUT,'FigureS2_Q_SSS_computed.mat'), ...
    'Q','Y','STATS','ANNUAL','YEARS','RADIUS_KM','STABLE_FRACTION', ...
    'ADAPTER_YEARS','MONTHLY_VOLUME_KM3','MONTHLY_COVERAGE', ...
    'MONTHLY_VALID_DAYS','MONTHLY_CALENDAR_DAYS');
fprintf('Supplementary Figure S2 saved: %s\n',OUT);


% Publication caption note.
captionFile=fullfile(OUT,'FigureS2_caption.txt');
fid=fopen(captionFile,'w');
fprintf(fid,['Figure S2. Relationships between May–August river discharge ' ...
    'and September SSS anomalies across the four Arctic river–shelf systems. ' ...
    'Sample sizes and Pearson correlation coefficients are given in each ' ...
    'panel. Asterisks indicate nominal two-sided significance (p < 0.05; ' ...
    'uncorrected for multiple comparisons).\n']);
fclose(fid);

%% Local function: original monthly ESA CCI NetCDF only
function S=readOriginalSeptember(folder,years,mlon,mlat,radius)
    first=dir(fullfile(folder,'2010','*-20100915-fv5.5.nc'));
    assert(numel(first)==1, ...
        'Expected one 2010 September ESA CCI fv5.5 file (check product version)');
    f=fullfile(first(1).folder,first(1).name);
    lon=double(ncread(f,'lon'));lat=double(ncread(f,'lat'));
    assert(isequal(size(lon),size(lat)),'ESA grid longitude/latitude mismatch');
    [nx,ny]=size(lon);
    roiFull=false(nx,ny,4);
    for s=1:3
        roiFull(:,:,s)=withinDistanceKm(lon,lat,mlon(s),mlat(s),radius);
    end
    roiFull(:,:,4)=withinDistanceKm(lon,lat,mlon(4),mlat(4),radius) | ...
                  withinDistanceKm(lon,lat,mlon(5),mlat(5),radius);
    ids=find(any(roiFull,3)&isfinite(lon)&isfinite(lat));
    S.lon=lon(ids);S.lat=lat(ids);
    S.roi=false(numel(ids),4);
    for s=1:4
        tmp=roiFull(:,:,s);S.roi(:,s)=tmp(ids);
    end
    S.sss=nan(numel(ids),numel(years),'single');
    for iy=1:numel(years)
        yy=years(iy);
        ff=dir(fullfile(folder,sprintf('%04d',yy), ...
            sprintf('*-%04d0915-fv5.5.nc',yy)));
        if numel(ff)~=1
            warning('ESA CCI September %d: missing/ambiguous fv5.5 NetCDF',yy);
            continue;
        end
        fn=fullfile(ff(1).folder,ff(1).name);
        t=double(ncread(fn,'time'));
        dt=datetime(1970,1,1)+days(t(1));
        assert(year(dt)==yy&&month(dt)==9, ...
            'Wrong date in ESA NetCDF file: %s',fn);
        z=reshape(double(ncread(fn,'sss')),nx,ny);
        q1=reshape(double(ncread(fn,'sss_qc')),nx,ny);
        q2=reshape(double(ncread(fn,'isc_qc')),nx,ny);
        q3=reshape(double(ncread(fn,'lsc_qc')),nx,ny);
        good=isfinite(z)&z>=0&z<=45&q1==0&q2==0&q3==0;
        v=z(ids);v(~good(ids))=NaN;
        S.sss(:,iy)=single(v);
        fprintf('ESA CCI %04d September: valid union pixels %d\n',yy,nnz(isfinite(v)));
    end
end

function ok=withinDistanceKm(lon,lat,x,y,radius)
    dlon=mod(lon-x+180,360)-180;
    a=sind((lat-y)/2).^2+cosd(lat).*cosd(y).*sind(dlon/2).^2;
    ok=2*6371*asin(sqrt(min(1,max(0,a))))<=radius;
end
