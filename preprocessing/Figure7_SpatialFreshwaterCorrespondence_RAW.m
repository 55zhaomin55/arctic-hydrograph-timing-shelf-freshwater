
%% ========================================================================
% FIGURE 7 | SPATIAL CORRESPONDENCE OF APRIL AND SEPTEMBER FWC
% Main map displays only the detrended April-September FWC correlation field.
% Four river-shelf systems retain the original independent 2x2 map layout.
% Primary TOPAZ method: fixed-Z trapezoids + local-linear bottom extrapolation.
% Spatial mask: cells valid in all 84 months under BOTH bottom-closure methods.
% Table A2 prints only detrended area-weighted median r and positive/negative
% area fractions in the MATLAB Command Window. Raw/FDR diagnostics are retained
% internally for audit; no CSV or other tabular files are exported.
% No stippling is plotted: detrended pixelwise BH-FDR area is zero
% in all four systems. The map is therefore interpreted descriptively, not as
% a field of individually significant grid-cell relationships.
%
% REQUIREMENTS: M_Map + TOPAZ4 original monthly NetCDF.
% Correlation maps describe statistical associations, not tagged-water transport
% or causal freshwater retention.
%% ========================================================================
clear;clc;close all;
assert(exist('m_proj','file')==2&&exist('m_coast','file')==2, ...
       'M_Map is required for this geographical plot.');
%% 1. ORIGINAL DATA, SYSTEM DEFINITIONS AND FIXED DOMAIN
cfg = openresearch_config();
TOPAZ=cfg.topazDir;
OUT=cfg.processedOutputRoot;
if ~isfolder(OUT),mkdir(OUT);end
assert(isfolder(TOPAZ),'Original TOPAZ4 folder not found: %s',TOPAZ);
YEARS=(2010:2023)'; NY=numel(YEARS);
MON=4:9; NM=6; NT=NY*NM; NS=4;
SYSTEMS={'Mackenzie-Beaufort','Kolyma-East Siberian', ...
         'Lena-Laptev','Ob-Yenisei-Kara'};
DISPLAY_NAMES={'Mackenzie–Beaufort','Kolyma–East Siberian', ...
               'Lena–Laptev','Ob–Yenisei–Kara'};
MOUTH_LONS={-136.5,160,130,[80 70]};
MOUTH_LATS={69.5,70,72,[73 73]};
COL=[48 107 149;200 113 76;100 150 135;151 128 171]/255;
OUTER_KM=450; BMIN=5; BMAX=200; CAP=50; SREF=34.8;
MIN_FIXED=30;
% FYI these are physically distinct definitions:
% 450 km: horizontal mouth-radius selection.
% 5-200 m: bottom bathymetry mask, not vertical integration.
% 0-50 m: equivalent freshwater content depth integral.

%% 2. ORIGINAL TOPAZ4 REFERENCE GRID, POLAR AREA, AND MARINE DOMAINS
f0=locateTOPAZ(TOPAZ,2010,4);
lonAll=double(ncread(f0,'longitude'));
latAll=double(ncread(f0,'latitude'));
bathy=double(ncread(f0,'model_depth'));
xx=double(ncread(f0,'x')); yy=double(ncread(f0,'y'));
zz=double(ncread(f0,'depth')); zz=zz(:);
assert(isequal(size(lonAll),size(latAll),size(bathy)), ...
    'TOPAZ lon/lat/bathymetry grid shapes differ.');
assert(isequal(size(lonAll),[numel(xx) numel(yy)]), ...
    'TOPAZ projected grid shape differs.');
nz=find(zz>=CAP,1,'first');
assert(~isempty(nz)&&nz>=2&&abs(zz(1))<1e-6, ...
       'Expected TOPAZ depth levels from 0 m to at least 50 m.');
Z=zz(1:nz);
dx=abs(median(diff(xx)))*100;dy=abs(median(diff(yy)))*100;
assert(dx>0&&dy>0&&dx<100&&dy<100, ...
    'TOPAZ projected grid spacing unexpected.');
AREA=dx*dy*((1+sind(latAll))/2).^2; % km^2
REG=struct([]);
for s=1:NS
 d=inf(size(lonAll));
 for m=1:numel(MOUTH_LONS{s})
  d=min(d,geoDistanceKm(lonAll,latAll,MOUTH_LONS{s}(m),MOUTH_LATS{s}(m)));
 end
 wet=d<=OUTER_KM&isfinite(bathy)&bathy>=BMIN&bathy<=BMAX& ...
     isfinite(lonAll)&isfinite(latAll);
 [ii,jj]=find(wet);
 assert(~isempty(ii),'No shelf cells for %s',SYSTEMS{s});
 REG(s).ix=min(ii):max(ii);REG(s).iy=min(jj):max(jj);
 ix=REG(s).ix;iy=REG(s).iy;
 REG(s).wet=wet(ix,iy);
 REG(s).lon=lonAll(ix,iy);REG(s).lat=latAll(ix,iy);
 REG(s).bottom=min(bathy(ix,iy),CAP);
 REG(s).area=AREA(ix,iy);
 REG(s).ids=find(REG(s).wet);
 REG(s).FWC_A=nan(numel(REG(s).ids),NT,'single'); % constant-bottom comparison
 REG(s).FWC_C=nan(numel(REG(s).ids),NT,'single'); % Phase-3 primary linear-bottom closure
 fprintf('%s initial shelf pixels: %d\n',SYSTEMS{s},numel(REG(s).ids));
end

%% 3. RECOMPUTE ORIGINAL 84 MONTHS: FWC FROM SALINITY PROFILES
for yi=1:NY
 for mi=1:NM
  fn=locateTOPAZ(TOPAZ,YEARS(yi),MON(mi));
  it=(yi-1)*NM+mi;
  for s=1:NS
   ix=REG(s).ix;iy=REG(s).iy;
   so=readTOPAZCube(fn,'so',ix,iy,nz);
   fwcA=integrateFreshwaterConstantBottom(so,Z,REG(s).bottom,REG(s).wet,SREF);
   fwcC=integrateFreshwaterLinearBottom(so,Z,REG(s).bottom,REG(s).wet,SREF);
   REG(s).FWC_A(:,it)=single(fwcA(REG(s).ids));
   REG(s).FWC_C(:,it)=single(fwcC(REG(s).ids));
  end
 end
 fprintf('Original TOPAZ4 freshwater processing: %d (%d/%d)\n',YEARS(yi),yi,NY);
end

%% 4. JOINT 84-MONTH FOOTPRINT FOR BOTH VERTICAL CLOSURES
% The primary FWV values use local-linear bottom extrapolation, while the
% footprint is fixed to cells valid under both audited bottom closures.
FWV=nan(NY,NM,NS);
N_FIXED=zeros(NS,1);AREA_FIXED=nan(NS,1);
for s=1:NS
 FA=double(REG(s).FWC_A);
 F=double(REG(s).FWC_C);
 fixed=all(isfinite(FA),2)&all(isfinite(F),2);
 assert(nnz(fixed)>=MIN_FIXED, ...
   'Less than %d joint common cells for %s',MIN_FIXED,SYSTEMS{s});
 REG(s).fixed=fixed;
 A=REG(s).area(REG(s).ids);af=A(fixed);
 N_FIXED(s)=nnz(fixed);AREA_FIXED(s)=sum(af);
 vals=(af'*F(fixed,:))/1000;
 for yi=1:NY
  FWV(yi,:,s)=vals((yi-1)*NM+(1:NM));
 end
end

expectedFixed=[489;1438;1241;2448];
assert(isequal(N_FIXED,expectedFixed), ...
 ['Joint 84-month mask counts differ from the Phase-2/Phase-3 audit. ' ...
  'Check TOPAZ source files and both vertical-closure validity rules.']);

%% 5. COMPUTE RAW AND DETRENDED APRIL-SEPTEMBER SPATIAL CORRELATIONS
% Main figure uses the detrended correlation field only.
% Raw values and raw/detrended pixelwise significance diagnostics are retained.
MAP=struct([]); QC=table(); SUMMARY=table();
yearCentered=double(YEARS)-mean(double(YEARS));
yearSS=sum(yearCentered.^2);
nAnnual=numel(YEARS);

for s=1:NS
 R=REG(s);fixed=R.fixed;ids=R.ids;
 FA=double(R.FWC_A);
 F=double(R.FWC_C); % Phase-3 primary local-linear bottom closure
 A=F(:,1:NM:NT);
 B=F(:,NM:NM:NT);
 assert(size(A,2)==NY&&size(B,2)==NY,'Monthly indices incorrect.');

 % Raw across-year Pearson correlation.
 am=mean(A,2,'omitnan');bm=mean(B,2,'omitnan');
 aa=bsxfun(@minus,A,am);bb=bsxfun(@minus,B,bm);
 denRaw=sqrt(sum(aa.^2,2).*sum(bb.^2,2));
 rRaw=sum(aa.*bb,2)./denRaw;
 rRaw(~fixed|denRaw<1e-10)=NaN;
 rRaw=max(-1,min(1,rRaw));

 % Detrend April and September series independently at every pixel.
 betaA=(aa*yearCentered)/yearSS;
 betaB=(bb*yearCentered)/yearSS;
 aaDet=aa-betaA*yearCentered';
 bbDet=bb-betaB*yearCentered';
 denDet=sqrt(sum(aaDet.^2,2).*sum(bbDet.^2,2));
 rDet=sum(aaDet.*bbDet,2)./denDet;
 rDet(~fixed|denDet<1e-10)=NaN;
 rDet=max(-1,min(1,rDet));

 % Pixelwise two-sided p-values: raw df=n-2; detrended partial r df=n-3.
 pRaw=nan(size(rRaw));pDet=nan(size(rDet));
 validRaw=fixed&isfinite(rRaw)&isfinite(denRaw)&denRaw>=1e-10;
 validDet=fixed&isfinite(rDet)&isfinite(denDet)&denDet>=1e-10;

 perfect=validRaw&abs(rRaw)>=1-1e-12;pRaw(perfect)=0;
 regular=validRaw&~perfect;
 if any(regular)
  t2=(nAnnual-2).*(rRaw(regular).^2)./max(eps,1-rRaw(regular).^2);
  pRaw(regular)=betainc((nAnnual-2)./(nAnnual-2+t2),(nAnnual-2)/2,0.5);
 end

 perfect=validDet&abs(rDet)>=1-1e-12;pDet(perfect)=0;
 regular=validDet&~perfect;
 if any(regular)
  t2=(nAnnual-3).*(rDet(regular).^2)./max(eps,1-rDet(regular).^2);
  pDet(regular)=betainc((nAnnual-3)./(nAnnual-3+t2),(nAnnual-3)/2,0.5);
 end

 qRaw=bhAdjustLocal(pRaw);
 qDet=bhAdjustLocal(pDet);
 sigRaw=isfinite(qRaw)&qRaw<0.05;
 sigDet=isfinite(qDet)&qDet<0.05;

 % Map coordinates and area weights on the exact joint 84-month footprint.
 lonC=R.lon(ids);latC=R.lat(ids);areaC=R.area(ids);
 valid=fixed&isfinite(rRaw)&isfinite(rDet)&isfinite(areaC)&areaC>0;
 if ~any(valid),error('No valid per-cell correlations: %s',SYSTEMS{s});end

 MAP(s).lon=lonC(valid);MAP(s).lat=latC(valid);
 MAP(s).r=rDet(valid);                 % plotted field: detrended r only
 MAP(s).rawR=rRaw(valid);
 MAP(s).pRaw=pRaw(valid);MAP(s).qRaw=qRaw(valid);
 MAP(s).pDet=pDet(valid);MAP(s).qDet=qDet(valid);
 MAP(s).area=areaC(valid);
 MAP(s).allLon=lonC;MAP(s).allLat=latC;
 MAP(s).n=nnz(valid);

 % Area-weighted summaries for the raw and detrended fields.
 w=areaC(valid);rr=rRaw(valid);rd=rDet(valid);
 qr=qRaw(valid);qd=qDet(valid);totalArea=sum(w);
 rawMedian=weightedMedian(rr,w);
 detMedian=weightedMedian(rd,w);
 rawMean=sum(w.*rr)/totalArea;
 detMean=sum(w.*rd)/totalArea;
 rawPositive=100*sum(w(rr>0))/totalArea;
 rawNegative=100*sum(w(rr<0))/totalArea;
 rawFDRTotal=100*sum(w(qr<0.05))/totalArea;
 detPositive=100*sum(w(rd>0))/totalArea;
 detNegative=100*sum(w(rd<0))/totalArea;
 detFDRPositive=100*sum(w(qd<0.05&rd>0))/totalArea;
 detFDRNegative=100*sum(w(qd<0.05&rd<0))/totalArea;
 detFDRTotal=100*sum(w(qd<0.05))/totalArea;
 signFlip=100*sum(w(rr.*rd<0))/totalArea;

 SUMMARY=[SUMMARY;table(string(SYSTEMS{s}),nnz(valid),totalArea, ...
    rawMedian,rawMean,rawPositive,rawNegative,rawFDRTotal, ...
    detMedian,detMean,detPositive,detNegative, ...
    detFDRPositive,detFDRNegative,detFDRTotal,signFlip, ...
   'VariableNames',{'System','CommonCells84','ShelfArea_km2', ...
   'Raw_AreaWeightedMedianR','Raw_AreaWeightedMeanR','Raw_PctAreaPositive', ...
   'Raw_PctAreaNegative','Raw_PctAreaFDRSignificant', ...
   'Detrended_AreaWeightedMedianR','Detrended_AreaWeightedMeanR', ...
   'Detrended_PctAreaPositive','Detrended_PctAreaNegative', ...
   'Detrended_PctAreaFDRPositive','Detrended_PctAreaFDRNegative', ...
   'Detrended_PctAreaFDRTotal','PctAreaSignFlipRawVsDetrended'})]; %#ok<AGROW>

 k=find(valid);
 oneSystem=table(repmat(string(SYSTEMS{s}),numel(k),1), ...
   lonC(k),latC(k),areaC(k),rRaw(k),pRaw(k),qRaw(k),sigRaw(k), ...
   rDet(k),pDet(k),qDet(k),sigDet(k), ...
   'VariableNames',{'System','Longitude','Latitude','Area_km2', ...
   'Raw_AprilSeptember_FWC_r','Raw_P_twoSided','Raw_Q_BH_FDR','Raw_FDR05', ...
   'Detrended_AprilSeptember_FWC_r','Detrended_P_twoSided', ...
   'Detrended_Q_BH_FDR','Detrended_FDR05'});
 QC=[QC;oneSystem]; %#ok<AGROW>
 fprintf('%-26s: spatial correlations calculated (%d valid cells).\n', ...
    SYSTEMS{s},MAP(s).n);
end

%% 6. PRINT CONCISE SPATIAL SUMMARY IN THE MATLAB COMMAND WINDOW
% The command-window summary reports the detrended spatial statistics shown in Figure 7:
% area-weighted median r and area fractions with positive/negative r.
% All area percentages are weighted by TOPAZ grid-cell area.
% Raw correlations and FDR diagnostics remain calculated internally for audit,
% but are intentionally not included in this concise table.
% No table/CSV/XLSX file is written.

fprintf('\n');
fprintf('SPATIAL SUMMARY. Detrended April-September FWC correlations\n');
fprintf('Four Arctic shelf systems | 2010-2023 | 450-km radius | 5-200 m shelf | 0-50 m FWC\n\n');

fprintf('%-25s | %22s | %17s | %18s\n', ...
    'River-shelf system','Area-weighted median r','Positive area (%)','Negative area (%)');
fprintf('%s\n',repmat('-',1,91));

for s=1:NS
    fprintf('%-25s | %22.3f | %17.1f | %18.1f\n', ...
        DISPLAY_NAMES{s}, ...
        SUMMARY.Detrended_AreaWeightedMedianR(s), ...
        SUMMARY.Detrended_PctAreaPositive(s), ...
        SUMMARY.Detrended_PctAreaNegative(s));
end

fprintf('\nNotes: r denotes the grid-cell Pearson correlation between April and September FWC after linear detrending.\n');
fprintf('Area percentages are weighted by TOPAZ grid-cell area.\n');
fprintf('No CSV or spreadsheet output is generated.\n\n');


%% 7. FOUR-PANEL MAP OF APRIL-SEPTEMBER FWC SPATIAL CORRESPONDENCE
% Four-system maps show the detrended field; no significance stippling is added because no grid cells pass within-system BH-FDR.
C.ocean=[236 245 250]/255; C.land=[246 245 241]/255;
C.coast=[124 140 151]/255; INK=[37 49 58]/255;
fig=figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[1.5 1.5 17.8 15.6],'InvertHardcopy','off');
% Balanced 2 x 2 map layout with a shared colour bar.
pos=[.025 .545 .425 .385; .485 .545 .425 .385; ...
     .025 .12 .425 .385; .485 .12 .425 .385];
ax=gobjects(1,NS);
for s=1:NS
    ax(s)=axes('Parent',fig,'Units','normalized','Position',pos(s,:), ...
        'Color',C.ocean,'Layer','top','Box','on','LineWidth',.65, ...
        'FontName','Arial','FontSize',7.6,'XColor',C.coast,'YColor',C.coast);
    hold(ax(s),'on');

    % Use the full selected footprint, including cells with undefined r,
    % to define bounds. Include all river mouths (two in the Kara system).
    lonAllPlot=wrapNear(MAP(s).allLon,mean(MOUTH_LONS{s}));
    mouthLonPlot=wrapNear(MOUTH_LONS{s},mean(MOUTH_LONS{s}));
    latAllPlot=MAP(s).allLat;
    ok=isfinite(lonAllPlot)&isfinite(latAllPlot);
    xGeo=[lonAllPlot(ok(:)); mouthLonPlot(:)];
    yGeo=[latAllPlot(ok(:)); MOUTH_LATS{s}(:)];
    assert(~isempty(xGeo)&&all(isfinite(xGeo))&&all(isfinite(yGeo)), ...
        'Cannot determine plotting extent for %s.',SYSTEMS{s});

    dx=max(xGeo)-min(xGeo); dy=max(yGeo)-min(yGeo);
    padLon=max(1.0,0.10*dx); padLat=max(0.65,0.12*dy);
    lonLim=[min(xGeo)-padLon, max(xGeo)+padLon];
    lat0=max(45,min(yGeo)-padLat);
    lat1=min(86,max(yGeo)+padLat);

    % Preserve map aspect ratio without changing the underlying grid data.
    y0=log(tand(45+lat0/2)); y1=log(tand(45+lat1/2));
    x0=lonLim(1)*pi/180; x1=lonLim(2)*pi/180;
    targetAR=pos(s,3)/pos(s,4);
    xSpan=x1-x0; ySpan=y1-y0;
    if xSpan/ySpan < targetAR
        newX=targetAR*ySpan; xc=(x0+x1)/2;
        x0=xc-newX/2; x1=xc+newX/2;
    else
        newY=xSpan/targetAR; yc=(y0+y1)/2;
        y0=yc-newY/2; y1=yc+newY/2;
    end
    lonLim=[x0 x1]*180/pi;
    latLim=2*atan(exp([y0 y1]))*180/pi-90;
    latLim(1)=max(45,latLim(1)); latLim(2)=min(86,latLim(2));
    assert(diff(lonLim)>0&&diff(latLim)>0,'Invalid map limits for %s.',SYSTEMS{s});

    axes(ax(s));
    m_proj('mercator','lon',lonLim,'lat',latLim);
    m_grid('box','on','xtick',[],'ytick',[], ...
        'backgroundcolor',C.ocean,'linewidth',0.55,'color',[.80 .85 .88]);
    m_coast('patch',C.land,'edgecolor',C.coast,'linewidth',0.55);

    lon=wrapNear(MAP(s).lon,mean(MOUTH_LONS{s}));
    lat=MAP(s).lat;
    [X,Y]=m_ll2xy(lon,lat);
    v=isfinite(X)&isfinite(Y)&isfinite(MAP(s).r);
    scatter(ax(s),X(v),Y(v),8.0,MAP(s).r(v),'filled', ...
        'MarkerEdgeColor','none');

    % No stippling: detrended pixelwise BH-FDR area is zero in all systems.
    colormap(ax(s),divergingPalette(257)); caxis(ax(s),[-1 1]);

    for j=1:numel(mouthLonPlot)
        m_plot(mouthLonPlot(j),MOUTH_LATS{s}(j),'^', ...
            'MarkerFaceColor',[.74 .28 .21], ...
            'MarkerEdgeColor','w','LineWidth',0.4,'MarkerSize',5.2);
    end
    title(ax(s),sprintf(DISPLAY_NAMES{s}), ...
        'FontName','Arial','FontSize',8.0,'FontWeight','bold', ...
        'Color',INK,'Interpreter','none');
    text(ax(s),0.45,0.035, ...
        sprintf('Area-weighted median r = %s',fmt(SUMMARY.Detrended_AreaWeightedMedianR(s))), ...
        'Units','normalized','FontName','Arial','FontSize',6.6, ...
        'FontWeight','bold','Color',INK,'BackgroundColor','w', ...
        'Margin',3,'VerticalAlignment','bottom','Clipping','on');
    set(ax(s),'Units','normalized','Position',pos(s,:));
end

% Shared colour bar.
colormap(fig,divergingPalette(257));
cb=colorbar(ax(4),'eastoutside');
cb.Units='normalized'; cb.Position=[.925 .365 .012 .31];
cb.FontName='Arial'; cb.FontSize=7.2; cb.LineWidth=.6;
cb.Ticks=-1:0.5:1;
cb.Label.String='Detrended April–September FWC correlation (r)';
cb.Label.FontName='Arial'; cb.Label.FontSize=7.2; cb.Label.Color=INK;
for s=1:NS, set(ax(s),'Units','normalized','Position',pos(s,:)); end

drawnow;
exportgraphics(fig,fullfile(OUT,'Figure7_SpatialFreshwaterCorrespondence_REVISED.png'), ...
    'Resolution',600,'BackgroundColor','white');

figureDataDir = fullfile(cfg.processedOutputRoot,'Figure7');
if ~isfolder(figureDataDir), mkdir(figureDataDir); end
savefig(fig,fullfile(figureDataDir,'Figure7.fig'));
writetable(QC,fullfile(figureDataDir,'Figure7_QC.csv'));
writetable(SUMMARY,fullfile(figureDataDir,'Figure7_SUMMARY.csv'));



% These correlations describe interannual statistical associations only;
% they do not establish river-origin freshwater transport or causality.

%% LOCAL FUNCTIONS (self-contained, no external scripts required)
function fn=locateTOPAZ(folder,yr,mo)
 ff=dir(fullfile(folder,sprintf('%04d',yr), ...
     sprintf('*_%04d%02d15_*.nc',yr,mo)));
 assert(numel(ff)==1,'Missing/duplicate TOPAZ4 %04d-%02d',yr,mo);
 fn=fullfile(ff(1).folder,ff(1).name);
 tt=double(ncread(fn,'time'));
 dt=datetime(1950,1,1)+hours(tt(1));
 assert(year(dt)==yr&&month(dt)==mo,'TOPAZ time stamp mismatch: %s',fn);
end
function lonOut=wrapNear(lon,lonCentre)
% Equivalent longitude representation nearest local map centre (display only).
lonOut=lonCentre+mod(double(lon)-lonCentre+180,360)-180;
end
function d=geoDistanceKm(lon,lat,lon0,lat0)
 dl=mod(lon-lon0+180,360)-180;
 h=sind((lat-lat0)/2).^2+cosd(lat).*cosd(lat0).*sind(dl/2).^2;
 d=2*6371*asin(sqrt(max(0,min(1,h))));
end
function S=readTOPAZCube(fn,v,ix,iy,nz)
 S=double(ncread(fn,v,[ix(1) iy(1) 1 1],[numel(ix) numel(iy) nz 1]));
 S=reshape(S,numel(ix),numel(iy),nz);
 S(~isfinite(S)|abs(S)>1e10)=NaN;
end
function FWC=integrateFreshwaterConstantBottom(S,Z,H,wet,Sref)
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

function FWC=integrateFreshwaterLinearBottom(S,Z,H,wet,Sref)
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

function [r,p,n]=corrRobust(x,y)
 x=double(x(:));y=double(y(:));v=isfinite(x)&isfinite(y);
 n=nnz(v);r=NaN;p=NaN;
 if n<5,return;end
 x=x(v);y=y(v);
 if std(x)<1e-12||std(y)<1e-12,return;end
 cc=corrcoef(x,y);r=cc(1,2);r=max(-1,min(1,r));
 if abs(r)>=1,p=0;return;end
 t=r*sqrt((n-2)/max(eps,1-r*r));
 p=betainc((n-2)/(n-2+t*t),(n-2)/2,.5);
end
function [r,p,n]=corrDetrended(x,y,years)
 x=double(x(:));y=double(y(:));years=double(years(:));
 ok=isfinite(x)&isfinite(y)&isfinite(years);n=nnz(ok);r=NaN;p=NaN;
 if n<6,return;end
 Z=[ones(n,1) years(ok)-mean(years(ok))];
 ex=x(ok)-Z*(Z\x(ok));ey=y(ok)-Z*(Z\y(ok));
 [r,~,~]=corrRobust(ex,ey);
 if isfinite(r)
  t=r*sqrt((n-3)/max(eps,1-r*r));
  p=betainc((n-3)/(n-3+t*t),(n-3)/2,.5);
 end
end
function q=bhAdjustLocal(p)
% Benjamini-Hochberg FDR adjustment for valid pixelwise tests within one system.
 p=double(p(:));
 finiteP=isfinite(p);p(finiteP)=max(0,min(1,p(finiteP)));
 q=nan(size(p));ok=isfinite(p);
 pv=p(ok);m=numel(pv);if m==0,return;end
 [ps,ord]=sort(pv);
 qs=ps.*m./(1:m)';
 for k=m-1:-1:1,qs(k)=min(qs(k),qs(k+1));end
 qs=min(qs,1);tmp=nan(m,1);tmp(ord)=qs;q(ok)=tmp;
end

function s=fmt(x)
 if isfinite(x),s=sprintf('%+.2f',x);else,s='NA';end
end
function setPaperAxes(ax,ink)
 set(ax,'FontName','Arial','FontSize',9.5,'LineWidth',.82, ...
    'Box','off','TickDir','out','XColor',ink,'YColor',ink, ...
    'GridAlpha',.15);grid(ax,'on');
end
function cm=divergingPalette(n)
 cm=interp1([1 (n+1)/2 n], ...
  [[53 106 155];[250 250 248];[190 100 78]]/255,(1:n)');
end
function wmed=weightedMedian(x,w)
 x=x(:);w=w(:);ok=isfinite(x)&isfinite(w)&w>0;
 if ~any(ok),wmed=NaN;return;end
 x=x(ok);w=w(ok);[x,idx]=sort(x);w=w(idx);
 hit=find(cumsum(w)>=sum(w)/2,1,'first');wmed=x(hit);
end
