%% FIGURE 11 | Kolyma August FWC anomalies and surface-current context
% Recalculate August FWC anomalies and surface-current context from original TOPAZ4 NetCDF.
% ORIGINAL monthly TOPAZ4 NetCDF 2010-2023, not saved steps / previous CSV.
% 5-200m bathymetric mask within 450km, 0-50m FWC (Sref=34.8).
% 84-month fixed valid cells for August pixel anomalies.
% Surface-current arrows are context only, not freshwater transport or causal proof.
% Arrows are drawn at identical common-valid grid locations in both years.
% Requires M_Map.
clear;clc;close all;
CFG=openresearch_config();
OUT=fullfile(CFG.outputRoot,'Figure11');if ~isfolder(OUT),mkdir(OUT);end
TOPAZ=CFG.topazDir;
assert(isfolder(TOPAZ),'TOPAZ folder absent');
assert(exist('m_proj','file')==2 && exist('m_ll2xy','file')==2,...
 'M_Map m_proj/m_ll2xy required on path');
YEARS=(2010:2023)'; NY=numel(YEARS);MONTHS=4:9;NM=6;NT=NY*NM;
CASE=[2019 2022];RADIUS=450;MIN_BATH=5;MAX_BATH=200;
MAX_DEPTH=50;SREF=34.8; MOUTH_LON=160;MOUTH_LAT=70;
BLUE=[48 107 149]/255;ORANGE=[200 113 76]/255;
COL=[BLUE;ORANGE]; C.ocean=[236 245 250]/255;
C.land=[246 245 241]/255;C.coast=[125 140 149]/255;
INK=[43 53 63]/255;
f0=locateTOPAZ(TOPAZ,2010,4);
lonAll=double(ncread(f0,'longitude'));
latAll=double(ncread(f0,'latitude'));
bathAll=double(ncread(f0,'model_depth'));
assert(isequal(size(lonAll),size(latAll),size(bathAll)),...
 'TOPAZ original grid mismatch');
xx=double(ncread(f0,'x'));yy=double(ncread(f0,'y'));
zAll=double(ncread(f0,'depth'));zAll=zAll(:);
nz=find(zAll>=MAX_DEPTH,1,'first');assert(~isempty(nz)&&nz>=2,'Depth unavailable');
z=zAll(1:nz);dAll=gcKm(lonAll,latAll,MOUTH_LON,MOUTH_LAT);
eligibleAll=isfinite(lonAll)&isfinite(latAll)&isfinite(bathAll)&...
 bathAll>=MIN_BATH&bathAll<=MAX_BATH;
wetAll=eligibleAll & dAll<=RADIUS;
[ii,jj]=find(wetAll);assert(~isempty(ii),'No Kolyma shelf cells');
ix=max(1,min(ii)-1):min(size(wetAll,1),max(ii)+1);
iy=max(1,min(jj)-1):min(size(wetAll,2),max(jj)+1);
nx=numel(ix);ny=numel(iy);
lon=lonAll(ix,iy);lat=latAll(ix,iy);wet=wetAll(ix,iy);
eligible=eligibleAll(ix,iy);dist=dAll(ix,iy);
H=min(bathAll(ix,iy),MAX_DEPTH);ids=find(wet);np=numel(ids);
areaGrid=abs(median(diff(xx))*median(diff(yy)))*10000.*...
 ((1+sind(lat))/2).^2;
areaV=areaGrid(ids);
% Native TOPAZ velocity x/y components rotated to east/north.
[ex,nxhat,ey,nyhat]=gridUnitVectors(lon,lat);
F=nan(np,NT,'single');VE=cell(1,2);VN=cell(1,2);
for yridx=1:NY
 for mi=1:NM
  yr=YEARS(yridx);mo=MONTHS(mi);it=(yridx-1)*NM+mi;
  fn=locateTOPAZ(TOPAZ,yr,mo);
  s=readTOPAZcube(fn,'so',ix,iy,nz);
  fwc=calcFWC(s,z,H,wet,SREF);
  F(:,it)=single(fwc(ids));
  cs=find(CASE==yr,1);
  if ~isempty(cs) && mo==8
   u=double(ncread(fn,'vxo',[ix(1) iy(1) 1 1],[nx ny 1 1]));
   v=double(ncread(fn,'vyo',[ix(1) iy(1) 1 1],[nx ny 1 1]));
   u=reshape(u,nx,ny);v=reshape(v,nx,ny);
   ve=u.*ex+v.*ey;vn=u.*nxhat+v.*nyhat;
   bad=~isfinite(u)|~isfinite(v)|abs(u)>5|abs(v)>5|~wet;
   ve(bad)=NaN;vn(bad)=NaN;
   VE{cs}=ve(ids);VN{cs}=vn(ids);
  end
 end
 fprintf('Original TOPAZ: %d complete (%d/%d)\n',YEARS(yridx),yridx,NY);
end
common=all(isfinite(F),2);assert(nnz(common)>=30,...
 'Insufficient pixels valid in ALL 84 months; stop before drawing');
idsLon=lon(ids);idsLat=lat(ids);
allCellsF=double(F(common,:));pixArea=areaV(common);
FWV=sum(bsxfun(@times,allCellsF,pixArea),1)/1000;
AUG=6*(0:NY-1)+5;climAug=mean(double(F(common,AUG)),2);
mapDelta=cell(1,2);monthly=nan(NM,2);
mapLon=idsLon(common);mapLat=idsLat(common);
for k=1:2
 j=find(YEARS==CASE(k),1);
 monthly(:,k)=FWV((j-1)*NM+(1:NM))';
 mapDelta{k}=double(F(common,(j-1)*NM+5))-climAug;
end
%% 2. MAP DATA EXPORT
vall=sort(abs([mapDelta{1};mapDelta{2}]));
lim=max(.25,ceil(vall(max(1,round(.98*numel(vall))))*2)/2);
mapData=table(mapLon,mapLat,mapDelta{1},mapDelta{2}, ...
 'VariableNames',{'Longitude','Latitude','FWCAnomAug2019_m','FWCAnomAug2022_m'});
writetable(mapData,fullfile(OUT,'Figure11_Kolyma_AugFWC_pixels.csv'));

%% 3. FIGURE 11: AUGUST FWC ANOMALIES AND SURFACE-CURRENT CONTEXT
fig11=figure('Color','w','Renderer','painters','Units','centimeters', ...
 'Position',[2 2 24.5 12.0]);
axL=axes('Parent',fig11,'Units','normalized','Position',[.055 .225 .405 .68]);
axR=axes('Parent',fig11,'Units','normalized','Position',[.535 .225 .405 .68]);
MAP_LON=[floor(min(mapLon)-1.2) ceil(max(mapLon)+1.2)];
MAP_LAT=[max(65,floor(min(mapLat)-.75)) min(82,ceil(max(mapLat)+.75))];
[ringLon,ringLat]=geodesicRing(MOUTH_LON,MOUTH_LAT,RADIUS);
arrowKmPerMps=320;
vall=sort(abs([mapDelta{1};mapDelta{2}]));
lim=max(.25,ceil(vall(max(1,round(.98*numel(vall))))*2)/2);
for k=1:2
 if k==1,ax=axL;else,ax=axR;end
 axes(ax);hold(ax,'on');
 m_proj('mercator','lon',MAP_LON,'lat',MAP_LAT);
 m_grid('box','on','xtick',round(linspace(MAP_LON(1)+2,MAP_LON(2)-2,3)), ...
  'ytick',round(linspace(MAP_LAT(1)+1,MAP_LAT(2)-1,3)), ...
  'fontsize',8,'fontname','Arial','backgroundcolor',C.ocean, ...
  'color',[.79 .84 .88],'linewidth',.5);
 m_coast('patch',C.land,'edgecolor',C.coast,'linewidth',.65);
 ok=isfinite(mapDelta{k});[xp,yp]=m_ll2xy(mapLon(ok),mapLat(ok));
 scatter(ax,xp,yp,24,mapDelta{k}(ok),'s','filled','MarkerEdgeColor','none');
 colormap(ax,divergingLocal(257));caxis(ax,[-lim lim]);
 m_line(ringLon,ringLat,'LineStyle','--','Color',[.30 .39 .49],'LineWidth',.9);
 m_coast('line','Color',C.coast,'LineWidth',.65);
 m_plot(MOUTH_LON,MOUTH_LAT,'^','MarkerSize',5, ...
  'MarkerFaceColor',[.74 .27 .20],'MarkerEdgeColor','w');
 % Draw both years' arrows at IDENTICAL geographic grid locations.
 % The common site mask requires valid August velocity components in both
 % years, plus valid FWC anomalies in both years. Only vector values differ.
 uThis=VE{k}; vThis=VN{k};
 u2019=VE{1}; v2019=VN{1}; u2022=VE{2}; v2022=VN{2};
 if ~isempty(uThis)&&~isempty(vThis)&&~isempty(u2019)&&~isempty(v2019) ...
       &&~isempty(u2022)&&~isempty(v2022)
  uThis=uThis(common); vThis=vThis(common);
  u2019=u2019(common); v2019=v2019(common);
  u2022=u2022(common); v2022=v2022(common);
  commonArrowSites=isfinite(u2019)&isfinite(v2019)& ...
      isfinite(u2022)&isfinite(v2022)& ...
      isfinite(mapDelta{1})&isfinite(mapDelta{2});
  site=find(commonArrowSites);
  stride=max(1,ceil(numel(site)/32));
  site=site(1:stride:end);
  if ~isempty(site)
   drawGeoVelocityArrows(ax,mapLon(site),mapLat(site), ...
       uThis(site),vThis(site),arrowKmPerMps,.78);
  end
 end
 % Add a geographic velocity reference arrow in panel (a) only.
 % The arrow is placed north of the 450-km ring to minimize overlap with data.
 if k==1
  qLon=MAP_LON(2)-3.3;
  qLat=MAP_LAT(2)-0.48;
  drawGeoVelocityArrows(ax,qLon,qLat,0.1,0,arrowKmPerMps,1.0);
  m_text(qLon+0.2,qLat-0.28,'0.1 m/s', ...
   'Interpreter','tex','FontName','Arial','FontSize',7.8, ...
   'Color',INK,'HorizontalAlignment','center');
 end
 title(ax,sprintf('August %d',CASE(k)),'FontName','Arial','FontSize',9.5,'FontWeight','normal');
 text(ax,-.01,1.045,sprintf('(%c)',char('a'+k-1)), ...
  'Units','normalized','FontName','Arial','FontSize',11,'FontWeight','bold','Clipping','off');
end
% Raise the colorbar and draw its label separately to avoid clipping.
cb=colorbar(axR,'southoutside');
cb.Units='normalized';
cb.Position=[.335 .145 .330 .022];
cb.FontName='Arial';cb.FontSize=8.5;cb.Ticks=linspace(-lim,lim,5);
cb.Label.String='';
annotation(fig11,'textbox',[.29 .075 .42 .045], ...
 'String','August FWC anomaly (m)','EdgeColor','none', ...
 'HorizontalAlignment','center','VerticalAlignment','middle', ...
 'FontName','Arial','FontSize',9,'Color',[.15 .18 .21]);
set(axL,'Position',[.055 .225 .405 .68]);
set(axR,'Position',[.535 .225 .405 .68]);
drawnow;
exportgraphics(fig11,fullfile(OUT,'Figure11_Kolyma_August_FWC_States.png'),'Resolution',600,'BackgroundColor','white');
exportgraphics(fig11,fullfile(OUT,'Figure11_Kolyma_August_FWC_States.pdf'),'ContentType','vector','BackgroundColor','white');
savefig(fig11,fullfile(OUT,'Figure11_Kolyma_August_FWC_States.fig'));
fidCap=fopen(fullfile(OUT,'Figure11_caption_notes.txt'),'w');
fprintf(fidCap,['底色：相对于2010–2023年August气候态的0–50 m FWC异常（m）。\n', ...
 '箭头：TOPAZ4表层流速，参考箭头为0.1 m s^{-1}；箭头仅表示流速，不代表淡水通量。\n', ...
 '虚线：距Kolyma河口450 km的地理距离边界；研究水深筛选为5–200 m。\n']);
fclose(fidCap);
fprintf('Figure 11 saved to %s\n',OUT);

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
function FWC=calcFWC(S,Z,H,wet,Sref)
    [nx,ny,nz]=size(S);FWC=zeros(nx,ny);
    bad=wet&(~isfinite(S(:,:,1))|S(:,:,1)<0|S(:,:,1)>45);
    for iz=1:nz-1
        dz=max(0,min(H,Z(iz+1))-Z(iz));
        active=wet&dz>1e-8;
        full=active&H>=Z(iz+1)-1e-8;
        part=active&~full;
        aa=S(:,:,iz);bb=S(:,:,iz+1);
        va=isfinite(aa)&aa>=0&aa<=45;
        vb=isfinite(bb)&bb>=0&bb<=45;
        bad=bad|(full&~(va&vb))|(part&~va);
        ok=full&va&vb;
        FWC(ok)=FWC(ok)+(1-(aa(ok)+bb(ok))/(2*Sref)).*dz(ok);
        ok=part&va;
        FWC(ok)=FWC(ok)+(1-aa(ok)/Sref).*dz(ok);
    end
    FWC(~(wet&~bad&H>0))=NaN;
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

function [lonRing,latRing]=geodesicRing(lon0,lat0,radiusKm)
theta=linspace(0,2*pi,360);delta=radiusKm/6371;
lat0r=deg2rad(lat0);lon0r=deg2rad(lon0);
lat=asin(sin(lat0r)*cos(delta)+cos(lat0r)*sin(delta).*cos(theta));
lon=lon0r+atan2(sin(theta).*sin(delta).*cos(lat0r), ...
 cos(delta)-sin(lat0r).*sin(lat));
lonRing=mod(rad2deg(lon)+180,360)-180;
latRing=rad2deg(lat);
end

function drawGeoVelocityArrows(ax,lon,lat,uEast,vNorth,kmPerMps,lineWidth)
    % Convert east/north surface velocity to visual displacement with a
    % single map scale. This does NOT represent particle travel distance.
    % Units of kmPerMps: plotted kilometres for 1 m/s, chosen for legibility.
    lon=double(lon(:));lat=double(lat(:));
    uEast=double(uEast(:));vNorth=double(vNorth(:));
    lon2=lon+kmPerMps.*uEast./(111.195*cosd(lat));
    lat2=lat+kmPerMps.*vNorth/111.195;
    [x1,y1]=m_ll2xy(lon,lat);
    [x2,y2]=m_ll2xy(lon2,lat2);
    quiver(ax,x1,y1,x2-x1,y2-y1,0, ...
        'Color',[.16 .22 .28],'LineWidth',lineWidth, ...
        'MaxHeadSize',.9,'AutoScale','off');
end

