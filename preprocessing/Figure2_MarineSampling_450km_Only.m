%% FIGURE 2 | METHODS: RIVER-SHELF MARINE SAMPLING DOMAINS
% A standalone MATLAB script; requires M_Map and original TOPAZ4 NetCDF.
% (a) 450-km geodesic mouth-centered reference circles ONLY (no shelf pixels).
% (b) Kolyma example: 450-km circle and 5-200-m marine shelf cells.
% A common outer sampling domain is shown; no near/distal partition.
% Does not display or calculate correlation results. Does not claim that
% ESA CCI SSS used the same sampling mask; verify SSS separately.
clear; clc; close all;
CFG = openresearch_config();
TOPAZ = CFG.topazDir;
OUT = fullfile(CFG.outputRoot,'Figure2');
if ~isfolder(OUT), mkdir(OUT); end
SEA_SHP = CFG.seaShapefile;
assert(exist('m_proj','file')==2 && exist('m_coast','file')==2, ...
    'Please install M_Map and add it to the MATLAB path.');

R_OUT = 450; BMIN = 5; BMAX = 200;
SYS = {'Mackenzie-Beaufort','Kolyma-East Siberian', ...
       'Lena-Laptev','Ob-Yenisei-Kara'};
MOUTH_LON = {-136.5,160,130,[80 70]};
MOUTH_LAT = {69.5,70,72,[73 73]};
SEA_LABELS = {'Beaufort Sea','East Siberian Sea','Laptev Sea','Kara Sea'};
SEA_LON = [-145 164 121 63]; SEA_LAT = [74.5 75.6 77.0 76.2];
RIVER_NAMES = {'Mackenzie','Kolyma','Lena','Yenisei','Ob'};
RIVER_LON = [-127 151 119 91 67];
RIVER_LAT = [67.0 67.1 68.4 68.8 67.4];
COLORS = [48 107 149;200 113 76;100 150 135;151 128 171]/255;
C.ocean=[236 245 250]/255;
C.land =[246 245 241]/255;
C.coast=[127 140 149]/255;
C.iho  =[163 143 111]/255;
C.grid =[200 213 221]/255;
C.text =[41 59 72]/255;
C.muted=[104 119 129]/255;

f = locateTOPAZ(TOPAZ,2010,4);
lon=double(ncread(f,'longitude'));
lat=double(ncread(f,'latitude'));
bath=double(ncread(f,'model_depth'));
assert(isequal(size(lon),size(lat),size(bath)), ...
    'TOPAZ4 longitude, latitude and model_depth do not align.');
marine=isfinite(lon)&isfinite(lat)&isfinite(bath)& ...
       bath>=BMIN & bath<=BMAX;
MASK=cell(4,1);
for s=1:4
    d=inf(size(lon));
    for j=1:numel(MOUTH_LON{s})
        d=min(d, greatCircleKm(lon,lat,MOUTH_LON{s}(j),MOUTH_LAT{s}(j)));
    end
    MASK{s}=marine & d<R_OUT;
    assert(nnz(MASK{s})>20,'No marine sampling cells for %s',SYS{s});
    fprintf('%-25s: %d shelf cells within 450 km\n', ...
        SYS{s},nnz(MASK{s}));
end

% Area diagnostics: use exactly the TOPAZ area expression in original code.
x=double(ncread(f,'x'));y=double(ncread(f,'y'));
dx=abs(median(diff(x)))*100;dy=abs(median(diff(y)))*100;
A=dx*dy*((1+sind(lat))/2).^2; % km2
System=string(SYS(:)); Ncells=zeros(4,1); Area_km2=zeros(4,1);
for s=1:4
    Ncells(s)=nnz(MASK{s}); Area_km2(s)=sum(A(MASK{s}));
end
writetable(table(System,Ncells,Area_km2), ...
    fullfile(OUT,'Figure2_marine_domain_inventory.csv'));

% (a) shows distance circles only; (b) shows the actual bathymetric marine
% domain clipped to 450 km. No 300-km split is defined in this figure.
fig=figure('Color','w','Renderer','painters', ...
    'Units','centimeters','Position',[2 2 29.0 16.2]);

%% (a) 450-km geographic sampling circles on Arctic polar map
ax1=axes('Parent',fig,'Position',[.015 .045 .510 .900]);
axes(ax1);hold on;
m_proj('stereographic','lat',90,'long',0,'radius',22.8);
m_grid('box','off','xtick',[],'ytick',[], ...
    'backgroundcolor',C.ocean,'color',C.grid,'linewidth',.55);
for lt=[70 80]
    phi=linspace(-180,180,721);
    m_line(phi,lt+zeros(size(phi)),'color',C.grid,'linewidth',.6);
end
m_coast('patch',C.land,'edgecolor',C.coast,'linewidth',.65);
plotIHO(SEA_SHP,C.iho,1.1);
% Deliberately do NOT plot marine cells or shelf outlines in panel (a).
% The colored rings show geographic distance domains, not actual sea-area
% masks, observation coverage, or number of valid marine grid cells.
RING_COLOR = [185 65 55]/255;  % 暗红色
for s=1:4
    for j=1:numel(MOUTH_LON{s})
        [ll,pp]=geodesicRing(MOUTH_LON{s}(j),MOUTH_LAT{s}(j),R_OUT);
        m_line(ll,pp,'LineStyle','--','Color',COLORS(s,:), ...
            'LineWidth',1.15);
        m_line(ll,pp, ...
            'LineStyle','--', ...
            'Color',RING_COLOR, ...
            'LineWidth',1.8);
    end
    m_text(SEA_LON(s),SEA_LAT(s),SEA_LABELS{s}, ...
        'FontName','Arial','FontSize',10,'FontWeight','bold', ...
        'FontAngle','italic','Color',C.text, ...
        'HorizontalAlignment','center');
end
for j=1:5
    m_text(RIVER_LON(j),RIVER_LAT(j),RIVER_NAMES{j}, ...
        'FontName','Arial','FontSize',10,'FontWeight','bold', ...
        'Color',C.muted,'HorizontalAlignment','center');
end
m_text(0,90,'Arctic Ocean','FontName','Arial','FontSize',12, ...
    'FontAngle','italic','Color',[.39 .53 .63], ...
    'HorizontalAlignment','center');

%% (b) Kolyma shelf sampling extent: ONE outer boundary only
ax2=axes('Parent',fig,'Position',[.565 .075 .410 .820]);
axes(ax2);hold on;
m_proj('mercator','lon',[142 178],'lat',[65.5 77.5]);
m_grid('box','on','xtick',[145 155 165 175], ...
    'ytick',[66 70 74],'fontsize',8, ...
    'backgroundcolor',C.ocean,'color',C.grid,'linewidth',.55);
m_coast('patch',C.land,'edgecolor',C.coast,'linewidth',.8);
plotIHO(SEA_SHP,C.iho,1.1);
s=2;
% Entire shelf mask, not divided into near and distal subdomains.
shelfCol=[225 155 118]/255;
showMarinePixels(lon,lat,MASK{s},shelfCol,7000,7.6);
m_contour(lon,lat,double(MASK{s}),[.5 .5], ...
    'LineColor',COLORS(s,:),'LineWidth',1.75);
[ll,pp]=geodesicRing(MOUTH_LON{s},MOUTH_LAT{s},R_OUT);
m_line(ll,pp,'LineStyle','--','Color',COLORS(s,:), ...
    'LineWidth',1.55);
m_plot(MOUTH_LON{s},MOUTH_LAT{s},'p','MarkerSize',10, ...
    'MarkerFaceColor',[.20 .24 .28],'MarkerEdgeColor','w', ...
    'LineWidth',.7);
m_text(160,68.5,'Kolyma mouth','FontName','Arial','FontSize',9, ...
    'FontWeight','bold','Color',C.text,'HorizontalAlignment','left');
m_text(166.6,74.15,'450 km','FontName','Arial','FontSize',9.2, ...
    'FontWeight','bold','Color',COLORS(s,:), ...
    'HorizontalAlignment','center','BackgroundColor',C.ocean,'Margin',1);
m_text(161.7,72.7,'Shelf domain (5–200 m)','FontName','Arial', ...
    'FontSize',9.1,'FontWeight','bold','Color',C.text, ...
    'HorizontalAlignment','center','BackgroundColor',C.ocean,'Margin',1);

% Panel headings contain only the panel letters, as requested.
annotation(fig,'textbox',[.052 .927 .4 .040], ...
    'String','(a)', ...
    'LineStyle','none','FontName','Arial','FontSize',13, ...
    'FontWeight','bold','Color',C.text);
annotation(fig,'textbox',[.584 .927 .40 .040], ...
    'String','(b)', ...
    'LineStyle','none','FontName','Arial','FontSize',13, ...
    'FontWeight','bold','Color',C.text);

drawnow;
exportgraphics(fig,fullfile(OUT,'Figure2_MarineSampling.png'), ...
    'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,fullfile(OUT,'Figure2_MarineSampling.pdf'), ...
    'ContentType','vector','BackgroundColor','white');
savefig(fig,fullfile(OUT,'Figure2_MarineSampling.fig'));
fprintf('\nFigure 2 saved in %s\n',OUT);

%% Local helpers
function fn=locateTOPAZ(folder,yr,mo)
    ff=dir(fullfile(folder,sprintf('%04d',yr), ...
        sprintf('*_%04d%02d15_*.nc',yr,mo)));
    assert(numel(ff)==1,'Expected one TOPAZ file: %04d-%02d',yr,mo);
    fn=fullfile(ff(1).folder,ff(1).name);
end
function d=greatCircleKm(lon,lat,lon0,lat0)
    dl=mod(lon-lon0+180,360)-180;
    h=sind((lat-lat0)/2).^2 + ...
      cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    d=2*6371*asin(sqrt(max(0,min(1,h))));
end
function [ll,pp]=geodesicRing(lon0,lat0,rKm)
    theta=linspace(0,2*pi,361); delta=rKm/6371;
    p0=deg2rad(lat0);l0=deg2rad(lon0);
    p=asin(sin(p0)*cos(delta)+cos(p0)*sin(delta).*cos(theta));
    l=l0+atan2(sin(theta).*sin(delta).*cos(p0), ...
        cos(delta)-sin(p0).*sin(p));
    ll=mod(rad2deg(l)+180,360)-180;pp=rad2deg(p);
    for j=numel(ll)-1:-1:1
        if abs(ll(j+1)-ll(j))>180
            ll=[ll(1:j) NaN ll(j+1:end)];
            pp=[pp(1:j) NaN pp(j+1:end)];
        end
    end
end
function plotIHO(file,edge,width)
    if ~isfile(file)||exist('shaperead','file')~=2,return;end
    try
        ss=shaperead(file);
        for j=1:numel(ss)
            if isfield(ss,'X') && ~isempty(ss(j).X)
                m_line(ss(j).X,ss(j).Y,'Color',edge,'LineWidth',width);
            end
        end
    catch ME
        warning('IHO marginal-sea boundaries unavailable: %s',ME.message);
    end
end
function showMarinePixels(lon,lat,mask,color,maxDots,dotSize)
    ii=find(mask);
    if isempty(ii),return;end
    jump=max(1,ceil(numel(ii)/maxDots));ii=ii(1:jump:end);
    m_plot(lon(ii),lat(ii),'.','Color',color, ...
        'MarkerSize',dotSize,'LineStyle','none');
end
