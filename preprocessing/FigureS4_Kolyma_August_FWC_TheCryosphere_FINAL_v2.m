%% FIGURE S4 | Kolyma August FWC anomalies and surface-current context
% Recalculate August FWC anomalies and surface-current context from original TOPAZ4 NetCDF.
% ORIGINAL monthly TOPAZ4 NetCDF 2010-2023, not saved steps / previous CSV.
% 5-200m bathymetric mask within 450km, 0-50m FWC (Sref=34.8).
% 84-month fixed valid cells for August pixel anomalies.
% Surface-current arrows are context only, not freshwater transport or causal proof.
% Arrows are drawn at identical common-valid grid locations in both years.
% Requires M_Map.
clear;clc;close all;
cfg = openresearch_config();
OUT=fullfile(cfg.processedOutputRoot,'Supplementary','FigureS4');if ~isfolder(OUT),mkdir(OUT);end
TOPAZ=cfg.topazDir;
assert(isfolder(TOPAZ),'TOPAZ folder absent');
assert(exist('m_proj','file')==2 && exist('m_ll2xy','file')==2,...
 'M_Map m_proj/m_ll2xy required on path');
YEARS=(2010:2023)'; NY=numel(YEARS);MONTHS=4:9;NM=6;NT=NY*NM;
CASE=[2019 2022];RADIUS=450;MIN_BATH=5;MAX_BATH=200;
MAX_DEPTH=50;SREF=34.8; MOUTH_LON=160;MOUTH_LAT=70;
BASIN=cfg.kolymaBasinMat;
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
writetable(mapData,fullfile(OUT,'FigureS4_Kolyma_AugFWC_pixels.csv'));

%% 3. THE CRYOSPHERE-STYLE SUPPLEMENTARY FIGURE S4
% Plot-only revision. Original TOPAZ data reading, FWC calculation,
% common 84-month mask, and current-vector calculations are retained.
% Only the local Kolyma catchment-boundary segment near the river mouth is shown.
assert(isfile(BASIN),'Kolyma basin boundary MAT file not found: %s',BASIN);
kb=load(BASIN,'kolyma');
assert(isfield(kb,'kolyma') && isnumeric(kb.kolyma) && size(kb.kolyma,1)==2, ...
    'Kolyma basin MAT must contain a 2-by-N variable named kolyma.');
basinXY=double(kb.kolyma);
basinValid=isfinite(basinXY(1,:)) & isfinite(basinXY(2,:));
assert(nnz(basinValid)>10,'Kolyma basin boundary contains too few valid points.');

% Figure and axes are initialized before the plotting loop.
figS4=figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[2 2 17.8 12.4],'InvertHardcopy','off');
axL=axes('Parent',figS4,'Units','normalized', ...
    'Position',[.045 .275 .425 .635]);
axR=axes('Parent',figS4,'Units','normalized', ...
    'Position',[.530 .275 .425 .635]);

% Keep the map focused on the shelf and the complete 450-km ring.
% The catchment boundary is clipped to a local neighbourhood of the mouth,
% rather than expanding the map to show the entire drainage basin.
MAP_LON=[145 175];
MAP_LAT=[65.5 75.5];

% Show only the basin-boundary segment that falls within the current map view.
% This keeps the mouth-adjacent part of the Kolyma basin visible without
% forcing the full drainage boundary into the panel. NaNs break disjoint pieces.
basinInView=isfinite(basinXY(1,:)) & isfinite(basinXY(2,:)) & ...
    basinXY(1,:)>=MAP_LON(1) & basinXY(1,:)<=MAP_LON(2) & ...
    basinXY(2,:)>=MAP_LAT(1) & basinXY(2,:)<=MAP_LAT(2);
basinLonLocal=basinXY(1,:);
basinLatLocal=basinXY(2,:);
basinLonLocal(~basinInView)=NaN;
basinLatLocal(~basinInView)=NaN;

[ringLon,ringLat]=geodesicRing(MOUTH_LON,MOUTH_LAT,RADIUS);
arrowKmPerMps=320;

vall=sort(abs([mapDelta{1};mapDelta{2}]));
lim=max(.25,ceil(vall(max(1,round(.98*numel(vall))))*2)/2);

for k=1:2
    if k==1
        ax=axL;
    else
        ax=axR;
    end
    axes(ax); hold(ax,'on');

    m_proj('mercator','lon',MAP_LON,'lat',MAP_LAT);
    m_grid('box','on', ...
        'xtick',round(linspace(MAP_LON(1)+2,MAP_LON(2)-2,3)), ...
        'ytick',round(linspace(MAP_LAT(1)+1,MAP_LAT(2)-1,3)), ...
        'fontsize',7.0,'fontname','Arial', ...
        'backgroundcolor',C.ocean, ...
        'color',[.60 .67 .73],'linewidth',.55);

    m_coast('patch',C.land,'edgecolor',C.coast,'linewidth',.55);

    % August FWC anomaly field.
    ok=isfinite(mapDelta{k});
    [xp,yp]=m_ll2xy(mapLon(ok),mapLat(ok));
    scatter(ax,xp,yp,12,mapDelta{k}(ok),'s','filled', ...
        'MarkerEdgeColor','none');
    colormap(ax,divergingLocal(257));
    caxis(ax,[-lim lim]);

    % 450-km distance ring and the local part of the Kolyma catchment boundary.
    m_line(ringLon,ringLat,'LineStyle','--', ...
        'Color',[.30 .39 .49],'LineWidth',.85);
    if nnz(isfinite(basinLonLocal) & isfinite(basinLatLocal))>1
        m_plot(basinLonLocal,basinLatLocal, ...
            'Color',[.68 .52 .42],'LineWidth',.80);
    end

    m_coast('line','Color',C.coast,'LineWidth',.55);

    % Kolyma river mouth.
    m_plot(MOUTH_LON,MOUTH_LAT,'^','MarkerSize',4.8, ...
        'MarkerFaceColor',[.74 .27 .20], ...
        'MarkerEdgeColor','w','LineWidth',.35);

    % Identical arrow locations are used in both panels; only velocity values differ.
    uThis=VE{k}; vThis=VN{k};
    u2019=VE{1}; v2019=VN{1};
    u2022=VE{2}; v2022=VN{2};

    if ~isempty(uThis)&&~isempty(vThis)&& ...
       ~isempty(u2019)&&~isempty(v2019)&& ...
       ~isempty(u2022)&&~isempty(v2022)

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
                uThis(site),vThis(site),arrowKmPerMps,.65);
        end
    end

    % Reference current arrow in panel (a).
    if k==1
        qLon=MAP_LON(2)-3.3;
        qLat=MAP_LAT(2)-0.55;
        drawGeoVelocityArrows(ax,qLon,qLat,0.1,0,arrowKmPerMps,.8);
        m_text(qLon+0.2,qLat-0.28,'0.1 m s^{-1}', ...
            'Interpreter','tex','FontName','Arial','FontSize',7.0, ...
            'Color',INK,'HorizontalAlignment','center');
    end

    % Put the basin name only once, on land in panel (a).
    if k==1
        m_text(151.5,67.5,'Kolyma Basin', ...
            'FontName','Arial','FontSize',7.8,'FontWeight','bold', ...
            'Color',INK,'HorizontalAlignment','center', ...
            'VerticalAlignment','middle','BackgroundColor','w');
    end


    title(ax,sprintf('August %d',CASE(k)), ...
        'FontName','Arial','FontSize',8.5, ...
        'FontWeight','bold','Color',INK);
    text(ax,-.005,1.035,sprintf('(%c)',char('a'+k-1)), ...
        'Units','normalized','FontName','Arial','FontSize',9.5, ...
        'FontWeight','bold','Color',INK,'Clipping','off');
end

% Shared horizontal colour bar; no separate mouth/radius key below the maps.
cb=colorbar(axR,'southoutside');
cb.Units='normalized';
cb.Position=[.345 .225 .31 .020];
cb.FontName='Arial'; cb.FontSize=7.2;
cb.Ticks=linspace(-lim,lim,5);
cb.Label.String='';
annotation(figS4,'textbox',[.34 .165 .32 .030], ...
    'String','August FWC anomaly (m)','EdgeColor','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontName','Arial','FontSize',7.8,'Color',INK);

set(axL,'Position',[.045 .275 .425 .635]);
set(axR,'Position',[.530 .275 .425 .635]);

% annotation(figS4,'textbox',[.425 .225 .15 .024], ...
%     'String','Dashed circle: 450 km radius','EdgeColor','none', ...
%     'HorizontalAlignment','center','VerticalAlignment','middle', ...
%     'FontName','Arial','FontSize',7.2,'Color',[.30 .39 .49]);

drawnow;
exportgraphics(figS4,fullfile(OUT,'FigureS4_Kolyma_August_FWC_States.png'), ...
    'Resolution',600,'BackgroundColor','white');
exportgraphics(figS4,fullfile(OUT,'FigureS4_Kolyma_August_FWC_States.pdf'), ...
    'ContentType','vector','BackgroundColor','white');
savefig(figS4,fullfile(OUT,'FigureS4_Kolyma_August_FWC_States.fig'));

fidCap=fopen(fullfile(OUT,'FigureS4_caption.txt'),'w');
fprintf(fidCap,['Figure S4. August freshwater content (FWC) anomalies and surface ' ...
    'currents over the Kolyma–East Siberian shelf in (a) 2019 and (b) 2022. ' ...
    'Shading shows August 0–50 m FWC anomalies relative to the 2010–2023 August ' ...
    'climatology. Arrows indicate TOPAZ surface currents; the reference arrow ' ...
    'corresponds to 0.1 m s−1. The brown line shows the visible part of the ' ...
    'Kolyma River basin boundary within the map window; the dashed circle marks the ' ...
    '450-km radius. ' ...
    'Both panels use the same valid-cell mask and colour scale. Current vectors ' ...
    'provide circulation context and do not represent freshwater transport.\n']);
fclose(fidCap);

fprintf('Figure S4 saved to %s\n',OUT);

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

