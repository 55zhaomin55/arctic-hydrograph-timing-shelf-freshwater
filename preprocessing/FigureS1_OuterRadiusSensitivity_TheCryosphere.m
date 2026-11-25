%% SUPPLEMENTARY FIGURE S1 | SENSITIVITY TO MARINE OUTER RADIUS
% Copernicus-style figure revision; numerical calculations are unchanged.
% Four Arctic river-shelf systems, original TOPAZ4 monthly NetCDF, 2010-2023.
% MAIN QUESTION: Are April FWV and April-September FWV-change patterns
% similar when the outer radius changes from 350 to 600 km?
%
% NOT a search for the radius with the largest correlation/significance.
% This figure does NOT test a 300-km near/distal shelf split.
% It does NOT trace river-origin freshwater or attribute the cause of FWV.
%
% Fixed settings for ALL cases:
%  - Sea-floor depth 5-200 m; upper 0-50 m FWC with Sref=34.8.
%  - Stable cells valid in all 84 monthly TOPAZ fields.
%  - Same month/year/reference salinity and same QC for every radius.
%  - Baseline 450-km radius; cross-radius correlations at the baseline
%    are mathematically 1 and must not be treated as independent evidence.
%
% ESA CCI September SSS uses its native valid-observation footprint (60%
% persistence across 14 Septembers, >=12 pixels and 45% per-year coverage).
% No M_Map, Mapping Toolbox or Statistics Toolbox required.
clear;clc;close all;
cfg = openresearch_config();
TOPAZ=cfg.topazDir;
ESA=cfg.esaDir;
OUT=fullfile(cfg.processedOutputRoot,'Supplementary','FigureS1');
if ~isfolder(OUT),mkdir(OUT);end
assert(isfolder(TOPAZ),'Original TOPAZ4 folder not found: %s',TOPAZ);
assert(isfolder(ESA),'Original ESA CCI folder not found: %s',ESA);

YEARS=(2010:2023)';MONTHS=4:9;NY=numel(YEARS);NM=numel(MONTHS);
RADII=[350 450 550 600];BASE_RADIUS=450;NR=numel(RADII);
BATH_MIN=5;BATH_MAX=200;ZCAP=50;SREF=34.8;
SYS={'Mackenzie-Beaufort','Kolyma-East Siberian', ...
     'Lena-Laptev','Ob-Yenisei-Kara'};
SHORT={'Mackenzie–Beaufort','Kolyma–East Siberian','Lena–Laptev','Ob–Yenisei–Kara'};
MLON={-136.5,160,130,[80 70]};
MLAT={69.5,70,72,[73 73]};
% Colour-vision-deficiency-friendly palette (blue, vermilion, green, purple).
COLORS=[0 114 178;213 94 0;0 158 115;204 121 167]/255;
NS=numel(SYS);

f0=findOriginalTOPAZ(TOPAZ,YEARS(1),MONTHS(1));
lonAll=double(ncread(f0,'longitude'));
latAll=double(ncread(f0,'latitude'));
bathAll=double(ncread(f0,'model_depth'));
xAll=double(ncread(f0,'x'));yAll=double(ncread(f0,'y'));
Zall=double(ncread(f0,'depth'));Zall=Zall(:);
assert(isequal(size(lonAll),size(latAll),size(bathAll)),'TOPAZ grid mismatch');
assert(isequal(size(lonAll),[numel(xAll) numel(yAll)]),'Unexpected native TOPAZ x/y');
nz=find(Zall>=ZCAP,1,'first');
assert(~isempty(nz)&&nz>=2&&abs(Zall(1))<1e-6,'TOPAZ depth cap unavailable');
Z=Zall(1:nz);
dx=abs(median(diff(xAll)))*100;dy=abs(median(diff(yAll)))*100;
Aall=dx*dy*((1+sind(latAll))/2).^2;

AREAS=nan(NS,NR);NPIX=zeros(NS,NR);COVERAGE=nan(NS,NR);
APR=nan(NY,NR,NS);DELTA=APR;
ANNUAL=table();REPORT=table();
for s=1:NS
    fprintf('\nSystem %d/4: %s\n',s,SYS{s});
    dist=inf(size(lonAll));
    for m=1:numel(MLON{s})
        dist=min(dist,gcKm(lonAll,latAll,MLON{s}(m),MLAT{s}(m)));
    end
    eligible=isfinite(lonAll)&isfinite(latAll)&isfinite(bathAll)& ...
        bathAll>=BATH_MIN&bathAll<=BATH_MAX&dist<=max(RADII);
    [ii,jj]=find(eligible);
    assert(~isempty(ii),'No marine cells for %s',SYS{s});
    ix=min(ii):max(ii);iy=min(jj):max(jj);
    wet=eligible(ix,iy);depth=min(bathAll(ix,iy),ZCAP);
    ids=find(wet);distVals=dist(ix,iy);distVals=distVals(ids);
    areaVals=Aall(ix,iy);areaVals=areaVals(ids);
    nWet=numel(ids);
    F=nan(nWet,NY*NM,'single');
    for ky=1:NY
        for km=1:NM
            it=(ky-1)*NM+km;
            fn=findOriginalTOPAZ(TOPAZ,YEARS(ky),MONTHS(km));
            S=readSalinity(fn,ix,iy,nz);
            fw=integrateFWC(S,Z,depth,wet,SREF);
            F(:,it)=single(fw(ids));
        end
        fprintf('  Read %04d (%d/%d)\n',YEARS(ky),ky,NY);
    end
    stable=all(isfinite(F),2);
    assert(nnz(stable)>=30,'Too few 84-month common cells: %s',SYS{s});
    for ir=1:NR
        rad=RADII(ir);
        domain=distVals<=rad;
        ref=stable&domain;
        areaRef=areaVals(ref);
        eligibleCount=nnz(domain);
        NPIX(s,ir)=nnz(ref);
        AREAS(s,ir)=sum(areaRef);
        COVERAGE(s,ir)=100*nnz(ref)/max(1,eligibleCount);
        assert(NPIX(s,ir)>=30,'Too few stable cells at %d km, %s',rad,SYS{s});
        FWV=sum(bsxfun(@times,double(F(ref,:)),areaRef),1)/1000;
        for ky=1:NY
            april=(ky-1)*NM+1;sept=ky*NM;
            APR(ky,ir,s)=FWV(april);
            DELTA(ky,ir,s)=FWV(sept)-FWV(april);
            ANNUAL=[ANNUAL;table(string(SYS{s}),YEARS(ky),rad, ...
                APR(ky,ir,s),DELTA(ky,ir,s), ...
                'VariableNames',{'System','Year','OuterRadius_km', ...
                'AprilFWV_km3','AprilSeptemberDeltaFWV_km3'})]; %#ok<AGROW>
        end
    end
end

%% Original ESA CCI: September SSS for every outer radius
% Satellite valid-pixel QC is product-specific, not the TOPAZ shelf mask.
% The SAME mouth geometry and 350/450/550/600-km options are used.
fprintf('\nReading original ESA CCI September SSS, 2010-2023 ...\n');
ss0=findSeptemberESA(ESA,YEARS(1));
lonESA=double(ncread(ss0,'lon'));latESA=double(ncread(ss0,'lat'));
assert(isequal(size(lonESA),size(latESA)),'ESA lon/lat grid mismatch');
[exn,eyn]=size(lonESA);
dESA=inf(numel(lonESA),NS);
for s=1:NS
    d=inf(size(lonESA));
    for m=1:numel(MLON{s})
        d=min(d,gcKm(lonESA,latESA,MLON{s}(m),MLAT{s}(m)));
    end
    dESA(:,s)=d(:);
end
idxESA=find(any(dESA<=max(RADII),2)& ...
    isfinite(lonESA(:))&isfinite(latESA(:)));
assert(~isempty(idxESA),'No ESA CCI pixels near shelf systems');
Sraw=nan(numel(idxESA),NY,'single');
for ky=1:NY
    fn=findSeptemberESA(ESA,YEARS(ky));
    z=double(ncread(fn,'sss',[1 1 1],[exn eyn 1]));
    q=double(ncread(fn,'sss_qc',[1 1 1],[exn eyn 1]));
    ice=double(ncread(fn,'isc_qc',[1 1 1],[exn eyn 1]));
    land=double(ncread(fn,'lsc_qc',[1 1 1],[exn eyn 1]));
    good=isfinite(z)&z>=0&z<=45&q==0&ice==0&land==0;
    pix=z(idxESA);pix(~good(idxESA))=NaN;
    Sraw(:,ky)=single(pix);
    fprintf('  ESA CCI: %04d complete\n',YEARS(ky));
end
ESA_SSS=nan(NY,NR,NS);ESA_NPIX=zeros(NS,NR);
ESA_NYEAR=zeros(NS,NR);
SSSQC=table();
for s=1:NS
    dist=dESA(idxESA,s);
    for ir=1:NR
        rad=RADII(ir);
        roi=dist<=rad;
        stable=roi & sum(isfinite(Sraw),2)>=ceil(.60*NY);
        ESA_NPIX(s,ir)=nnz(stable);
        for ky=1:NY
            good=stable&isfinite(Sraw(:,ky));
            cov=nnz(good)/max(1,nnz(stable));
            if nnz(good)>=12 && cov>=.45
                ESA_SSS(ky,ir,s)=mean(double(Sraw(good,ky)));
            end
            SSSQC=[SSSQC;table(string(SYS{s}),YEARS(ky),rad, ...
                nnz(stable),nnz(good),cov,ESA_SSS(ky,ir,s), ...
                'VariableNames',{'System','Year','OuterRadius_km', ...
                'ReferencePixels','ValidPixels','Coverage','SeptemberSSS_PSU'})]; %#ok<AGROW>
        end
        ESA_NYEAR(s,ir)=nnz(isfinite(ESA_SSS(:,ir,s)));
    end
end
writetable(SSSQC,fullfile(OUT,'FigureS1_ESA_SSS_QC.csv'));

% Compare each reference radius to 450 using standardized interannual
% anomalies. Standardize EACH series within its own region/radius.
iref=find(RADII==BASE_RADIUS,1);
APR_R=nan(NS,NR);DELTA_R=APR_R;SSS_R=APR_R;SSS_N=nan(NS,NR);
APR_RMS=APR_R;DELTA_RMS=APR_R;
for s=1:NS
    zAprBase=zscorePlain(APR(:,iref,s));
    zChangeBase=zscorePlain(DELTA(:,iref,s));
    for ir=1:NR
        zA=zscorePlain(APR(:,ir,s));
        zD=zscorePlain(DELTA(:,ir,s));
        APR_R(s,ir)=pearsonPlain(zA,zAprBase);
        DELTA_R(s,ir)=pearsonPlain(zD,zChangeBase);
        aa=ESA_SSS(:,ir,s);bb=ESA_SSS(:,iref,s);
        good=isfinite(aa)&isfinite(bb);
        SSS_N(s,ir)=nnz(good);
        SSS_R(s,ir)=pearsonPlain(aa,bb);
        APR_RMS(s,ir)=sqrt(mean((zA-zAprBase).^2));
        DELTA_RMS(s,ir)=sqrt(mean((zD-zChangeBase).^2));
        REPORT=[REPORT;table(string(SYS{s}),RADII(ir),NPIX(s,ir), ...
            AREAS(s,ir),COVERAGE(s,ir),APR_R(s,ir),DELTA_R(s,ir), ...
            APR_RMS(s,ir),DELTA_RMS(s,ir), ...
            ESA_NPIX(s,ir),ESA_NYEAR(s,ir),SSS_R(s,ir),SSS_N(s,ir), ...
            'VariableNames',{'System','OuterRadius_km','StableCells84', ...
            'StableArea_km2','StableFractionOfShelfCells_pct', ...
            'AprilAnomalyCorrelationTo450', ...
            'SeasonalChangeAnomalyCorrelationTo450', ...
            'AprilAnomaly_RMSzDifferenceTo450', ...
            'SeasonalChange_RMSzDifferenceTo450', ...
            'ESA_ReferencePixels','ESA_ValidYears', ...
            'ESA_SeptemberSSS_CorrTo450','ESA_PairedYears'})]; %#ok<AGROW>
    end
end
writetable(ANNUAL,fullfile(OUT,'FigureS1_annual_from_raw.csv'));
writetable(REPORT,fullfile(OUT,'FigureS1_radius_sensitivity.csv'));
disp(REPORT);

%% Figure S1: publication layout following Copernicus figure guidance
% Calculations above are unchanged. This section changes presentation only.
fig=figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[2 2 17.8 12.8]);

% Four panels with a dedicated strip above them for a shared legend.
ax=gobjects(2,2);
ax(1,1)=axes('Parent',fig,'Units','normalized', ...
    'Position',[.115 .565 .335 .275]);
ax(1,2)=axes('Parent',fig,'Units','normalized', ...
    'Position',[.600 .565 .335 .275]);
ax(2,1)=axes('Parent',fig,'Units','normalized', ...
    'Position',[.115 .135 .335 .275]);
ax(2,2)=axes('Parent',fig,'Units','normalized', ...
    'Position',[.600 .135 .335 .275]);

ink=[43 53 61]/255;
muted=[112 121 128]/255;
gridColour=[205 211 215]/255;
markers={'o','s','^','d'};

for j=1:4
    hold(ax(j),'on');
    set(ax(j),'FontName','Arial','FontSize',8.2, ...
        'Box','off','TickDir','out','TickLength',[.015 .015], ...
        'LineWidth',.75,'XColor',ink,'YColor',ink, ...
        'GridColor',gridColour,'GridAlpha',.42, ...
        'Layer','top');
    grid(ax(j),'on');
end

% Plot each system using a colour- and marker-distinct line.
for s=1:NS
    mk=markers{s};
    plot(ax(1,1),RADII,AREAS(s,:)/1000,'-', ...
        'Color',COLORS(s,:),'LineWidth',1.35, ...
        'Marker',mk,'MarkerFaceColor','w', ...
        'MarkerEdgeColor',COLORS(s,:),'MarkerSize',4.3);
    plot(ax(1,2),RADII,ESA_NPIX(s,:),'-', ...
        'Color',COLORS(s,:),'LineWidth',1.35, ...
        'Marker',mk,'MarkerFaceColor','w', ...
        'MarkerEdgeColor',COLORS(s,:),'MarkerSize',4.3);
    plot(ax(2,1),RADII,SSS_R(s,:),'-', ...
        'Color',COLORS(s,:),'LineWidth',1.35, ...
        'Marker',mk,'MarkerFaceColor','w', ...
        'MarkerEdgeColor',COLORS(s,:),'MarkerSize',4.3);
    plot(ax(2,2),RADII,DELTA_R(s,:),'-', ...
        'Color',COLORS(s,:),'LineWidth',1.35, ...
        'Marker',mk,'MarkerFaceColor','w', ...
        'MarkerEdgeColor',COLORS(s,:),'MarkerSize',4.3);
end

% Reference radius and consistent x-axis formatting.
panelOrder=[0 2 1 3]; % MATLAB linear indexing: TL, BL, TR, BR.
for j=1:4
    xline(ax(j),BASE_RADIUS,'--','Color',muted, ...
        'LineWidth',.9,'HandleVisibility','off');
    xlim(ax(j),[335 615]);
    xticks(ax(j),RADII);
    xlabel(ax(j),'Outer radius (km)', ...
        'FontName','Arial','FontSize',8.5,'Color',ink);
    text(ax(j),-.015,1.035,sprintf('(%c)',char('a'+panelOrder(j))), ...
        'Units','normalized','FontName','Arial','FontSize',10, ...
        'FontWeight','bold','Color',ink, ...
        'VerticalAlignment','bottom','Clipping','off');
end

ylabel(ax(1,1),'Stable shelf area (10^3 km^2)', ...
    'Interpreter','tex','FontName','Arial','FontSize',8.5,'Color',ink);
ylabel(ax(1,2),'Stable ESA CCI SSS reference pixels', ...
    'FontName','Arial','FontSize',8.5,'Color',ink);
ylabel(ax(2,1),{'September SSS correlation', ...
    'with 450 km reference (r)'}, ...
    'FontName','Arial','FontSize',8.5,'Color',ink);
ylabel(ax(2,2),{'April–September FWV-change correlation', ...
    'with 450 km reference (r)'}, ...
    'FontName','Arial','FontSize',8.5,'Color',ink);

% Keep the correlation panels on a common scale.
for j=1:2
    if j==1
        values=SSS_R(:);
    else
        values=DELTA_R(:);
    end
    values=values(isfinite(values));
    if isempty(values)
        lower=-1;
    else
        lower=max(-1,floor((min(values)-.05)*5)/5);
    end
    ylim(ax(2,j),[min(.8,lower) 1.05]);
end

% Shared legend in a dedicated, transparent full-figure axes.
% This avoids covering data in any of the four panels.
axLeg=axes('Parent',fig,'Units','normalized', ...
    'Position',[0 0 1 1],'Color','none','Visible','off');
hold(axLeg,'on');
legendHandles=gobjects(1,NS);
for s=1:NS
    legendHandles(s)=plot(axLeg,nan,nan,'-', ...
        'Color',COLORS(s,:),'LineWidth',1.35, ...
        'Marker',markers{s},'MarkerFaceColor','w', ...
        'MarkerEdgeColor',COLORS(s,:),'MarkerSize',4.3);
end
lg=legend(axLeg,legendHandles,SHORT, ...
    'Orientation','horizontal','NumColumns',4, ...
    'Box','off','FontName','Arial','FontSize',7.8);
lg.Units='normalized';
lg.Position=[.075 .915 .85 .045];
try
    lg.ItemTokenSize=[15 8];
catch
    % Retain MATLAB defaults on older releases.
end

drawnow;
exportgraphics(fig,fullfile(OUT,'FigureS1_OuterRadiusSensitivity.png'), ...
    'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,fullfile(OUT,'FigureS1_OuterRadiusSensitivity.pdf'), ...
    'ContentType','vector','BackgroundColor','white');
savefig(fig,fullfile(OUT,'FigureS1_OuterRadiusSensitivity.fig'));

% Paper-note: correlations at the 450-km reference radius equal 1 by
% construction; nested domains share cells and are not independent samples.
notes=fullfile(OUT,'FigureS1_interpretation_notes.txt');
fid=fopen(notes,'w');
fprintf(fid,'All numerical calculations are retained from the supplied source script.\n');
fprintf(fid,'450 km is the prespecified reference radius, not an optimized fit.\n');
fprintf(fid,'Panels (c,d) show interannual time-series correlations with the 450-km reference series.\n');
fprintf(fid,'Correlations at 450 km equal 1 by construction.\n');
fprintf(fid,'Nested domains share grid cells, so the radius comparisons are not independent.\n');
fprintf(fid,'Annual FWV comparisons use all 14 years; ESA SSS comparisons use valid paired years.\n');
fprintf(fid,'ESA CCI and TOPAZ4B retain their respective valid-data masks.\n');
fprintf(fid,'The figure evaluates sensitivity to domain radius, not mechanistic attribution.\n');
fclose(fid);

% Concise caption with the correct interpretation of panels (c,d).
captionFile=fullfile(OUT,'FigureS1_caption.txt');
fid=fopen(captionFile,'w');
fprintf(fid,['Figure S1. Sensitivity of shelf-domain metrics to the outer sampling radius: ' ...
    '(a) area of TOPAZ4B shelf cells satisfying the 5–200 m bathymetric criterion ' ...
    'and valid throughout all 84 monthly fields; (b) number of stable ESA CCI SSS ' ...
    'reference pixels; (c) interannual correlation of September SSS at each radius ' ...
    'with the 450 km reference series; and (d) interannual correlation of ' ...
    'April–September FWV changes with the 450 km reference series. Vertical dashed ' ...
    'lines indicate the 450 km reference radius. Correlations at this radius equal ' ...
    '1 by construction. ESA CCI and TOPAZ4B use their respective valid-data masks.\n']);
fclose(fid);


%% Local functions
function fn=findSeptemberESA(folder,yr)
    yrFolder=fullfile(folder,sprintf('%04d',yr));
    ff=dir(fullfile(yrFolder,sprintf('*-%04d0915-fv5.5.nc',yr)));
    if isempty(ff)
        ff=dir(fullfile(yrFolder,sprintf('*-%04d0915-*.nc',yr)));
    end
    assert(numel(ff)==1, ...
        'Expected exactly one ESA CCI September file for %d in %s',yr,yrFolder);
    fn=fullfile(ff(1).folder,ff(1).name);
end
function fn=findOriginalTOPAZ(folder,yr,mo)
    ff=dir(fullfile(folder,sprintf('%04d',yr), ...
        sprintf('*_%04d%02d15_*.nc',yr,mo)));
    assert(numel(ff)==1,'Missing or duplicate TOPAZ %d-%02d',yr,mo);
    fn=fullfile(ff(1).folder,ff(1).name);
    dt=datetime(1950,1,1)+hours(double(ncread(fn,'time')));
    assert(year(dt(1))==yr && month(dt(1))==mo,'TOPAZ file date mismatch');
end
function d=gcKm(lon,lat,lon0,lat0)
    dl=mod(lon-lon0+180,360)-180;
    h=sind((lat-lat0)/2).^2+cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    d=2*6371*asin(sqrt(max(0,min(1,h))));
end
function S=readSalinity(fn,ix,iy,nz)
    S=double(ncread(fn,'so',[ix(1) iy(1) 1 1], ...
        [numel(ix) numel(iy) nz 1]));
    S=reshape(S,numel(ix),numel(iy),nz);
    S(~isfinite(S)|abs(S)>1e10)=NaN;
end
function f=integrateFWC(S,Z,H,wet,Sref)
    [nx,ny,nz]=size(S);f=zeros(nx,ny);
    bad=wet&(~isfinite(S(:,:,1))|S(:,:,1)<0|S(:,:,1)>45);
    for k=1:nz-1
        dz=max(0,min(H,Z(k+1))-Z(k));
        active=wet&dz>1e-8;
        full=active&H>=Z(k+1)-1e-8;
        part=active&~full;
        a=S(:,:,k);b=S(:,:,k+1);
        va=isfinite(a)&a>=0&a<=45;vb=isfinite(b)&b>=0&b<=45;
        bad=bad|(full&~(va&vb))|(part&~va);
        ok=full&va&vb;
        f(ok)=f(ok)+(1-(a(ok)+b(ok))/(2*Sref)).*dz(ok);
        ok=part&va;
        f(ok)=f(ok)+(1-a(ok)/Sref).*dz(ok);
    end
    f(~(wet&~bad&H>0))=NaN;
end
function z=zscorePlain(x)
    x=double(x(:));
    assert(all(isfinite(x))&&std(x)>1e-12,'Invalid time series for z score');
    z=(x-mean(x))/std(x);
end
function r=pearsonPlain(x,y)
    x=double(x(:));y=double(y(:));
    ok=isfinite(x)&isfinite(y);
    if nnz(ok)<4||std(x(ok))<1e-12||std(y(ok))<1e-12
        r=NaN;return;
    end
    c=corrcoef(x(ok),y(ok));r=c(1,2);
end
