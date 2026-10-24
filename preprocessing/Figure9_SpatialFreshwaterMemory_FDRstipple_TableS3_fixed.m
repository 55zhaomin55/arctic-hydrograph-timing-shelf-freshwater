
%% ========================================================================
% FIGURE 9 | SPATIAL FOOTPRINT OF SPRING FRESHWATER-STATE PERSISTENCE
% Original TOPAZ4 April and September FWC, 2010-2023, 0-50 m.
% Each pixel: correlation (R) across YEARS of April FWC vs September FWC.
% All four river–shelf systems shown (not selected for sign/significance).
% Supplemental detrended correlation table exported for sensitivity.
% Pixelwise p-values are two-sided Pearson tests; BH-FDR is applied within each system.
% Stippling indicates q < 0.05. FDR adjusts multiplicity, not all spatial dependence.
%
% REQUIREMENTS: M_Map + TOPAZ4 original monthly NetCDF.
% NO river-origin tracer or causality can be inferred from this diagnostic.
%% ========================================================================
clear;clc;close all;
assert(exist('m_proj','file')==2&&exist('m_coast','file')==2, ...
       'M_Map is required for this geographical plot.');
%% 1. ORIGINAL DATA, SYSTEM DEFINITIONS AND FIXED DOMAIN
CFG=openresearch_config();
TOPAZ=CFG.topazDir;
assert(isfolder(TOPAZ),'Original TOPAZ4 folder not found: %s',TOPAZ);
YEARS=(2010:2023)'; NY=numel(YEARS);
MON=4:9; NM=6; NT=NY*NM; NS=4;
SYSTEMS={'Mackenzie-Beaufort','Kolyma-East Siberian', ...
         'Lena-Laptev','Ob-Yenisei-Kara'};
SHORT={'Mackenzie','Kolyma','Lena','Ob-Yenisei'};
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
 REG(s).FWC=nan(numel(REG(s).ids),NT,'single');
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
   fwc=integrateFreshwater(so,Z,REG(s).bottom,REG(s).wet,SREF);
   REG(s).FWC(:,it)=single(fwc(REG(s).ids));
  end
 end
 fprintf('Original TOPAZ4 freshwater processing: %d (%d/%d)\n',YEARS(yi),yi,NY);
end

%% 4. FIXED 84-MONTH FOOTPRINT FOR ALL YEARS AND MONTHS
FWV=nan(NY,NM,NS);
N_FIXED=zeros(NS,1);AREA_FIXED=nan(NS,1);
for s=1:NS
 F=double(REG(s).FWC);
 fixed=all(isfinite(F),2);
 assert(nnz(fixed)>=MIN_FIXED, ...
   'Less than %d common cells for %s',MIN_FIXED,SYSTEMS{s});
 REG(s).fixed=fixed;
 A=REG(s).area(REG(s).ids);af=A(fixed);
 N_FIXED(s)=nnz(fixed);AREA_FIXED(s)=sum(af);
 vals=(af'*F(fixed,:))/1000;  % m * km2 / 1000 = km3
 for yi=1:NY
  FWV(yi,:,s)=vals((yi-1)*NM+(1:NM));
 end
end
%% 5. COMPUTE PIXELWISE APRIL--SEPTEMBER MEMORY (14 YEAR PAIRS)
% Fixed 84-month footprint: no changing masks can manufacture correlation.
MAP=struct([]); QC=table(); SUMMARY=table();
for s=1:NS
 R=REG(s);fixed=R.fixed;
 ids=R.ids; nPix=numel(ids);
 F=double(R.FWC);
 A=F(:,1:NM:NT);  % April of each year, nPix x 14
 B=F(:,NM:NM:NT); % September of each year
 assert(size(A,2)==NY && size(B,2)==NY,'Monthly indices incorrect.');
 % Mean-centred correlation across years for every fixed marine pixel.
 am=mean(A,2,'omitnan');bm=mean(B,2,'omitnan');
 aa=bsxfun(@minus,A,am); bb=bsxfun(@minus,B,bm);
 numerator=sum(aa.*bb,2);den=sqrt(sum(aa.^2,2).*sum(bb.^2,2));
 r=numerator./den;r(~fixed|den<1e-10)=NaN;

 % Two-sided pixelwise Pearson tests across annual April/September pairs.
 % Apply BH-FDR separately within each river-shelf system.
 % Protect against floating-point round-off and invalid/near-perfect r values.
 nAnnual=size(A,2);
 r(~isfinite(r))=NaN;
 r=max(-1,min(1,r));
 validCorr=fixed & isfinite(r) & isfinite(den) & den>=1e-10;
 pPixel=nan(size(r));
 perfect=validCorr & abs(r)>=1-1e-12;
 pPixel(perfect)=0;
 regular=validCorr & ~perfect;
 if any(regular(:))
     rr=r(regular);
     t2=(nAnnual-2).*(rr.^2)./max(eps,1-rr.^2);
     xBeta=(nAnnual-2)./(nAnnual-2+t2);
     xBeta=max(0,min(1,xBeta));
     pPixel(regular)=betainc(xBeta,(nAnnual-2)/2,0.5);
 end
 pPixel(~validCorr)=NaN;
 qPixel=bhAdjustLocal(pPixel);
 sigPixel=isfinite(qPixel)&qPixel<0.05;

 % Trend removal sensitivity: per-pixel linear regression against year.
 yy=double(YEARS)-mean(double(YEARS));
 betaA=(aa*yy)/sum(yy.^2);betaB=(bb*yy)/sum(yy.^2);
 aaD=aa-betaA*yy';bbD=bb-betaB*yy';
 numD=sum(aaD.*bbD,2);
 denD=sqrt(sum(aaD.^2,2).*sum(bbD.^2,2));
 rd=numD./denD;rd(~fixed|denD<1e-10)=NaN;
 % Geographical pixel locations, weighted by true pixel area.
 lonC=R.lon(ids);latC=R.lat(ids);areaC=R.area(ids);
 valid=fixed&isfinite(r)&isfinite(areaC)&areaC>0;
 if ~any(valid),error('No valid per-cell memory correlations: %s',SYSTEMS{s});end
 MAP(s).lon=lonC(valid);MAP(s).lat=latC(valid);
 MAP(s).r=r(valid);MAP(s).rd=rd(valid);
 MAP(s).p=pPixel(valid);MAP(s).q=qPixel(valid);MAP(s).sig=sigPixel(valid);
 MAP(s).area=areaC(valid);
 MAP(s).allLon=lonC;MAP(s).allLat=latC;
 MAP(s).n=nnz(valid);

 % Area-weighted descriptive and FDR-significance summaries.
 denomArea=sum(areaC(valid));
 pPositive=100*sum(areaC(valid&r>0))/denomArea;
 pStrong=100*sum(areaC(valid&r>=.5))/denomArea;
 pNegative=100*sum(areaC(valid&r<0))/denomArea;
 pSig=100*sum(areaC(valid&sigPixel))/denomArea;
 pSigPositive=100*sum(areaC(valid&sigPixel&r>0))/denomArea;
 pSigNegative=100*sum(areaC(valid&sigPixel&r<0))/denomArea;
 rMed=weightedMedian(r(valid),areaC(valid));
 rMedDetrend=weightedMedian(rd(valid),areaC(valid));
 SUMMARY=[SUMMARY;table(string(SYSTEMS{s}),nnz(valid),denomArea, ...
   pPositive,pStrong,pNegative,pSig,pSigPositive,pSigNegative, ...
   rMed,rMedDetrend, ...
  'VariableNames',{'System','CommonCells84','ShelfArea_km2', ...
    'PctArea_PositiveR','PctArea_R_ge_0p5','PctArea_NegativeR', ...
    'PctArea_FDR_q_lt_0p05','PctArea_FDR_SignificantPositive', ...
    'PctArea_FDR_SignificantNegative','AreaWeightedMedianR', ...
    'AreaWeightedMedianR_Detrended'})]; %#ok<AGROW>
 k=find(valid);
 oneSystem=table(repmat(string(SYSTEMS{s}),numel(k),1), ...
  lonC(k),latC(k),areaC(k),r(k),pPixel(k),qPixel(k),sigPixel(k), ...
  rd(k),repmat(NY,numel(k),1), ...
  'VariableNames',{'System','Longitude','Latitude','Area_km2', ...
    'AprilSeptember_FWC_r','P_twoSided','Q_BH_FDR','Significant_FDR05', ...
    'Detrended_r','Years'});
 QC=[QC;oneSystem]; %#ok<AGROW>
 fprintf('%-26s: %d cells, median r=%+.2f (detrended %.2f), area r>=0.5: %.1f%%\n', ...
   SYSTEMS{s},MAP(s).n,rMed,rMedDetrend,pStrong);
end
OUT=fullfile(CFG.outputRoot,'Figure9');
if ~isfolder(OUT),mkdir(OUT);end
writetable(SUMMARY,fullfile(OUT,'Figure9_area_weighted_memory_summary.csv'));
writetable(QC,fullfile(OUT,'Figure9_every_cell_correlation.csv'));
writetable(SUMMARY,fullfile(OUT,'TableS3_Figure9_spatial_significance_summary.csv'));
writetable(table(string(SYSTEMS(:)),N_FIXED,AREA_FIXED, ...
 'VariableNames',{'System','FixedCells84','FixedArea_km2'}), ...
 fullfile(OUT,'Figure9_mask_qc.csv'));

%% 6. FOUR SYSTEMS: GEOGRAPHICAL DISTRIBUTION OF PIXELWISE CORRELATION
% Plot-only revision: all calculations and CSV outputs above are unchanged.
% Map limits are fitted to each system's actual 450-km sampled footprint
% plus every mouth marker. The four axes boxes have identical dimensions.
C.ocean=[236 245 250]/255; C.land=[246 245 241]/255;
C.coast=[124 140 151]/255; INK=[37 49 58]/255;
fig=figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[1.5 1.5 20 17.4],'InvertHardcopy','off');
pos=[.025 .535 .435 .405; .490 .535 .435 .405; ...
     .025 .070 .435 .405; .490 .070 .435 .405];
ax=gobjects(1,NS);

for s=1:NS
    ax(s)=axes('Parent',fig,'Units','normalized','Position',pos(s,:), ...
        'Color',C.ocean,'Layer','top','Box','on','LineWidth',0.75, ...
        'FontName','Arial','FontSize',8.5,'XColor',C.coast,'YColor',C.coast);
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

    % Geographic padding around actual sampled locations.
    dx=max(xGeo)-min(xGeo); dy=max(yGeo)-min(yGeo);
    padLon=max(1.0,0.10*dx); padLat=max(0.65,0.12*dy);
    lonLim=[min(xGeo)-padLon, max(xGeo)+padLon];
    lat0=max(45,min(yGeo)-padLat);
    lat1=min(86,max(yGeo)+padLat);

    % Expand in projected Mercator coordinates to match each axes box's
    % aspect ratio. This changes only the viewing limits, never pixel data.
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
    % Retain a high-Arctic view while ensuring the original footprint and
    % all mouth markers informed the bounds above.
    latLim(1)=max(45,latLim(1)); latLim(2)=min(86,latLim(2));
    assert(diff(lonLim)>0&&diff(latLim)>0,'Invalid map limits for %s.',SYSTEMS{s});

    axes(ax(s));
    m_proj('mercator','lon',lonLim,'lat',latLim);
    m_grid('box','on','xtick',[],'ytick',[], ...
        'backgroundcolor',C.ocean,'linewidth',0.65,'color',[.80 .85 .88]);
    m_coast('patch',C.land,'edgecolor',C.coast,'linewidth',0.65);

    lon=wrapNear(MAP(s).lon,mean(MOUTH_LONS{s}));
    lat=MAP(s).lat;
    [X,Y]=m_ll2xy(lon,lat);
    v=isfinite(X)&isfinite(Y)&isfinite(MAP(s).r);
    scatter(ax(s),X(v),Y(v),9,MAP(s).r(v),'filled', ...
        'MarkerEdgeColor','none');

    % Small black stippling marks cells significant after within-system BH-FDR.
    sig=MAP(s).sig & isfinite(X) & isfinite(Y);
    if any(sig)
        scatter(ax(s),X(sig),Y(sig),3.0,'k','.', ...
            'HandleVisibility','off');
    end
    colormap(ax(s),divergingPalette(257)); caxis(ax(s),[-1 1]);

    for j=1:numel(mouthLonPlot)
        m_plot(mouthLonPlot(j),MOUTH_LATS{s}(j),'^', ...
            'MarkerFaceColor',[.74 .28 .21], ...
            'MarkerEdgeColor','w','LineWidth',0.45,'MarkerSize',6.0);
    end
    title(ax(s),sprintf('(%c) %s',char('a'+s-1),SYSTEMS{s}), ...
        'FontName','Arial','FontSize',9.2,'FontWeight','bold', ...
        'Color',INK,'Interpreter','none');
    text(ax(s),0.025,0.035, ...
        sprintf('R = %s',fmt(SUMMARY.AreaWeightedMedianR(s))), ...
        'Units','normalized','FontName','Arial','FontSize',8.2, ...
        'FontWeight','bold','Color',INK,'BackgroundColor','w', ...
        'Margin',4,'VerticalAlignment','bottom','Clipping','on');
    set(ax(s),'Units','normalized','Position',pos(s,:));
end

% Colorbar uses its own column and does not control panel sizing.
colormap(fig,divergingPalette(257));
cb=colorbar(ax(4),'eastoutside');
cb.Units='normalized'; cb.Position=[.92 .315 .012 .365];
cb.FontName='Arial'; cb.FontSize=8; cb.LineWidth=0.65;
cb.Ticks=-1:0.5:1;
cb.Label.String='April–September FWC correlation (R)';
cb.Label.FontName='Arial'; cb.Label.FontSize=8.5; cb.Label.Color=INK;
for s=1:NS, set(ax(s),'Units','normalized','Position',pos(s,:)); end
%%
drawnow;
exportgraphics(fig,fullfile(OUT,'Figure9_SpatialMemory.png'), ...
    'Resolution',600,'BackgroundColor','white');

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
function FWC=integrateFreshwater(S,Z,H,wet,Sref)
 % TOPAZ original approach: trapezoidal for full layer, constant
 % salinity for last truncated layer, missing profile -> NaN.
 [nx,ny,nz]=size(S);FWC=zeros(nx,ny);
 bad=wet&(~isfinite(S(:,:,1))|S(:,:,1)<0|S(:,:,1)>45);
 for k=1:nz-1
  dz=max(0,min(H,Z(k+1))-Z(k));active=wet&dz>1e-8;
  full=active&H>=Z(k+1)-1e-8;part=active&~full;
  a=S(:,:,k);b=S(:,:,k+1);
  va=isfinite(a)&a>=0&a<=45;vb=isfinite(b)&b>=0&b<=45;
  bad=bad|(full&~(va&vb))|(part&~va);
  good=full&va&vb;
  FWC(good)=FWC(good)+dz(good).*(1-(a(good)+b(good))/(2*Sref));
  good=part&va;
  FWC(good)=FWC(good)+dz(good).*(1-a(good)/Sref);
 end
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
