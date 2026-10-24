%% ========================================================================
% SUPPLEMENTARY FIGURE S2 | RIVER INPUT AND SEPTEMBER SHELF SSS
% Four Arctic river-shelf systems, 2010-2023, one stand-alone script.
%
% Reads ORIGINAL corrected ArcticGRO MAT and ORIGINAL ESA CCI v5.5
% September monthly NetCDF files. No cached STEP/figure results are read.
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
CFG=openresearch_config();
OUT=fullfile(CFG.outputRoot,'Supplementary','FigureS2');
if ~isfolder(OUT), mkdir(OUT); end
RIVER=CFG.riverMat;
ESA_DIR=CFG.esaDir;
assert(isfile(RIVER),'Original ArcticGRO MAT missing: %s',RIVER);
assert(isfolder(ESA_DIR),'ESA CCI directory missing: %s',ESA_DIR);

YEARS=(2010:2023)'; NY=numel(YEARS);
RADIUS_KM=450;
STABLE_FRACTION=0.60;
MIN_VALID_PIXELS=12;
MIN_YEARLY_COVER=0.45;

SYSTEMS={'Mackenzie-Beaufort','Kolyma-East Siberian', ...
         'Lena-Laptev','Ob-Yenisei-Kara'};
RIVER_GROUPS={1,3,4,[5 6]};
MOUTH_LON=[-136.5,160,130,80,70];
MOUTH_LAT=[69.5,70,72,73,73];
COLORS=[48 107 149;200 113 76;100 150 135;151 128 171]/255;
INK=[39 49 57]/255;
MUTED=[101 111 120]/255;
GRID=[221 225 228]/255;

%% 2. Read original ArcticGRO May-Aug discharge input
D=load(RIVER,'years','monthly_volume_km3','monthly_coverage','river_names');
assert(size(D.monthly_volume_km3,2)==12 && ...
       size(D.monthly_volume_km3,3)==6, ...
       'Unexpected ArcticGRO volume dimensions (expected year x 12 x 6)');
assert(isequal(size(D.monthly_volume_km3),size(D.monthly_coverage)), ...
       'ArcticGRO volume/coverage arrays differ in size');
if isfield(D,'river_names')
    actual=lower(strtrim(string(D.river_names(:))));
    expected=lower(["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"]);
    assert(isequal(actual,expected), ...
        'Unexpected original river order: check RIVER_GROUPS before proceeding');
end
Q=nan(NY,4);
for iy=1:NY
    row=find(double(D.years(:))==YEARS(iy),1);
    if isempty(row),continue;end
    for s=1:4
        v=reshape(double(D.monthly_volume_km3(row,5:8,RIVER_GROUPS{s})),4,[]);
        c=reshape(double(D.monthly_coverage(row,5:8,RIVER_GROUPS{s})),4,[]);
        if all(isfinite(v(:))) && all(v(:)>=0) && ...
           all(isfinite(c(:))) && all(c(:)>=1-1e-6)
            Q(iy,s)=sum(v(:));
        end
    end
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
fig=figure('Color','w','Renderer','painters', ...
    'Units','centimeters','Position',[2 2 23.0 16.5]);
POS=[.100 .580 .355 .322; ... % upper left
     .590 .580 .355 .322; ... % upper right
     .100 .130 .355 .322; ... % lower left
     .590 .130 .355 .322];  % lower right

for s=1:4
    ax=axes('Parent',fig,'Position',POS(s,:));
    hold(ax,'on');
    ok=isfinite(Q(:,s)) & isfinite(Y(:,s));
    x=Q(ok,s); y=Y(ok,s);
    scatter(ax,x,y,42,'o','filled', ...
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
    set(ax,'FontName','Arial','FontSize',9.0,'LineWidth',.8, ...
        'TickDir','out','Box','off','GridColor',GRID, ...
        'GridAlpha',.35,'XColor',INK,'YColor',INK);
    grid(ax,'on');
    xlabel(ax,'May–Aug river input (km^3)','FontName','Arial','FontSize',9.2);
    ylabel(ax,'September SSS anomaly (PSU)','FontName','Arial','FontSize',9.2);
    text(ax,.00,1.07,sprintf('(%c) %s',char('a'+s-1),SYSTEMS{s}), ...
        'Units','normalized','FontName','Arial','FontSize',10.5, ...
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
    text(ax,.98,.045,sprintf('n = %d   r = %+.2f%s', ...
        STATS.N_Years(s),STATS.PearsonR(s),sig), ...
        'Units','normalized','FontName','Arial','FontSize',8.5, ...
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
    'Q','Y','STATS','ANNUAL','YEARS','RADIUS_KM','STABLE_FRACTION');
fprintf('Supplementary Figure S2 saved: %s\n',OUT);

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
