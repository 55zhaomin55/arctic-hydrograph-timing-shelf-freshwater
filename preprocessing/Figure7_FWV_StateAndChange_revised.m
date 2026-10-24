%% FIGURE 7 | April initial freshwater storage and seasonal changes
% TOPAZ4 original 2010-2023 April-September, full 84-month common footprint.
% 450km mouth radius, bathymetry 5-200m, reference S=34.8,
% upper 0-50 m. System-specific standardized anomaly to compare patterns.
% Note: storage changes are not directly river-tagged freshwater.
clear;clc;close all;
CFG=openresearch_config();
OUT=fullfile(CFG.outputRoot,'Figure7');if ~isfolder(OUT),mkdir(OUT);end
TOPAZ_DIR=CFG.topazDir;assert(isfolder(TOPAZ_DIR),'TOPAZ4 missing');
YEARS=(2010:2023)';NY=numel(YEARS);TOPAZ_MONTHS=4:9;
NT=NY*numel(TOPAZ_MONTHS);NS=4;READ_CURRENTS=false;
SYSTEMS={'Mackenzie-Beaufort','Kolyma-East Siberian','Lena-Laptev','Ob-Yenisei-Kara'};
SHORT={'Mackenzie','Kolyma','Lena','Kara'};
MOUTH_LON={-136.5,160,130,[80 70]};MOUTH_LAT={69.5,70,72,[73 73]};
RADIUS_KM=450;TOPAZ_BATH_MIN=5;TOPAZ_BATH_MAX=200;
TOPAZ_ZMAX=50;TOPAZ_SREF=34.8;TOPAZ_MIN_COMMON=30;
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
    REG(s).FWC=nan(numel(REG(s).ids),NT,'single');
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
            fwc=calcFWC(sal,z,REG(s).bath,REG(s).wet,TOPAZ_SREF);
            REG(s).FWC(:,t)=single(fwc(REG(s).ids));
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
FWV_Apr=nan(NY,NS);
MONTHLY_TABLE=table();
COMMON_CELLS=zeros(NS,1);COMMON_AREA=nan(NS,1);
for s=1:NS
    F=double(REG(s).FWC);
    common=all(isfinite(F),2); COMMON_CELLS(s)=nnz(common);
    assert(COMMON_CELLS(s)>=TOPAZ_MIN_COMMON, ...
        '%s has too few common 84-month shelf cells.',SYSTEMS{s});
    pixArea=REG(s).area(REG(s).ids);
    stableArea=pixArea(common);COMMON_AREA(s)=sum(stableArea);
    vals=sum(F(common,:).*stableArea,1)/1000;
    for iy=1:NY
        aprId=find(TY==YEARS(iy) & TM==4);
        assert(numel(aprId)==1,'TOPAZ April indexing mismatch.');
        FWV_Apr(iy,s)=vals(aprId);
    end
    tmp=table(repmat(string(SYSTEMS{s}),NT,1),TY,TM,vals(:), ...
       repmat(COMMON_CELLS(s),NT,1),repmat(COMMON_AREA(s),NT,1), ...
       'VariableNames',{'System','Year','Month','FWV_km3', ...
       'CommonCells84','CommonArea_km2'});
    MONTHLY_TABLE=[MONTHLY_TABLE;tmp]; %#ok<AGROW>
    fprintf('%-25s common 84-month TOPAZ cells: %d, area %.0f km2\n', ...
       SYSTEMS{s},COMMON_CELLS(s),COMMON_AREA(s));
end
writetable(MONTHLY_TABLE,fullfile(OUT,'Figure7_TOPAZ4_FWV_monthly.csv'));

%% 5. 84-month common-coverage TOPAZ freshwater evolution
% April and September FWV and near/distal FWC computed from identical
% within-system cells in all months/years. No previously saved CSV is read.
FWV_MONTH=nan(NY,6,NS);
FWC_NEAR=nan(NY,6,NS);
FWC_DIST=nan(NY,6,NS);
FWV_APR=nan(NY,NS); FWV_SEP=nan(NY,NS);
DELTA_FWV=nan(NY,NS); F_CONTRAST=nan(NY,NS);
NEAR_DFC=nan(NY,NS); DIST_DFC=nan(NY,NS);
CELL_QC=cell(NS,7);
for s=1:NS
    ff=double(REG(s).FWC);good=all(isfinite(ff),2);
    pix=REG(s).ids;
    a=REG(s).area(pix);
    dd=nan(size(a));
    % Original full grid coordinates are already in memory.
    lonCrop=lonT(REG(s).ix,REG(s).iy);
    latCrop=latT(REG(s).ix,REG(s).iy);
    dCrop=inf(size(lonCrop));
    for j=1:numel(MOUTH_LON{s})
        dCrop=min(dCrop,gcKm(lonCrop,latCrop,MOUTH_LON{s}(j),MOUTH_LAT{s}(j)));
    end
    dd=dCrop(pix);
    near=good & dd<300;
    distal=good & dd>=300 & dd<=450;
    assert(nnz(near)>=TOPAZ_MIN_COMMON && nnz(distal)>=TOPAZ_MIN_COMMON,...
       'Not enough stable near/distal TOPAZ pixels in %s',SYSTEMS{s});
    assert(all(isfinite(a(good))) && all(a(good)>0),...
        'Area error for TOPAZ shelf in %s',SYSTEMS{s});
    atot=sum(a(good));anear=sum(a(near));adist=sum(a(distal));
    fwv=sum(bsxfun(@times,ff(good,:),a(good)),1)/1000;
    fn=sum(bsxfun(@times,ff(near,:),a(near)),1)/anear;
    fd=sum(bsxfun(@times,ff(distal,:),a(distal)),1)/adist;
    for iy=1:NY
        ix0=(iy-1)*6+(1:6);
        FWV_MONTH(iy,:,s)=fwv(ix0);
        FWC_NEAR(iy,:,s)=fn(ix0);
        FWC_DIST(iy,:,s)=fd(ix0);
        FWV_APR(iy,s)=fwv(ix0(1));
        FWV_SEP(iy,s)=fwv(ix0(6));
        DELTA_FWV(iy,s)=fwv(ix0(6))-fwv(ix0(1));
        NEAR_DFC(iy,s)=fn(ix0(6))-fn(ix0(1));
        DIST_DFC(iy,s)=fd(ix0(6))-fd(ix0(1));
        F_CONTRAST(iy,s)=DIST_DFC(iy,s)-NEAR_DFC(iy,s);
    end
    CELL_QC(s,:)={string(SYSTEMS{s}),nnz(REG(s).wet),nnz(good),...
      nnz(near),nnz(distal),atot,anear};
    fprintf('%-25s: %4d 84-month cells, %4d near, %4d distal\n',...
       SYSTEMS{s},nnz(good),nnz(near),nnz(distal));
end
CELL_TABLE=cell2table(CELL_QC,'VariableNames',...
 {'System','AllShelfCells','StableCells84','NearCells','DistalCells',...
  'FixedArea_km2','NearArea_km2'});
writetable(CELL_TABLE,fullfile(OUT,'Figure7_TOPAZ4_spatial_QC.csv'));


%% 6. Final yearly standardized anomalies (each region has its own SD)
A=FWV_APR';D=DELTA_FWV';
ZA=nan(size(A));ZD=nan(size(D));
for si=1:NS
 assert(std(A(si,:))>0 && std(D(si,:))>0,'Zero FWV variability');
 ZA(si,:)=(A(si,:)-mean(A(si,:)))/std(A(si,:));
 ZD(si,:)=(D(si,:)-mean(D(si,:)))/std(D(si,:));
end
T=table();
for si=1:NS
 for iy=1:NY
  T=[T;table(string(SYSTEMS{si}),YEARS(iy),FWV_APR(iy,si),...
      FWV_SEP(iy,si),DELTA_FWV(iy,si),ZA(si,iy),ZD(si,iy),...
      'VariableNames',{'System','Year','AprilFWV_km3','SeptemberFWV_km3',...
       'AprilSeptemberChange_km3','AprilZ','ChangeZ'})]; %#ok<AGROW>
 end
end
writetable(T,fullfile(OUT,'Figure7_annual_FWV.csv'));
%% 7. Publication-ready Figure 7: spring storage vs. subsequent change
% The colormap is system-standardized (not km3). Both heatmaps use the same
% color limits. Outline only the two Kolyma case-study cells (2019, 2022),
% rather than entire year columns across unrelated shelf systems.
fig=figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[2 2 27.0 11.8]);
ink=[43 53 61]/255;
muted=[94 105 115]/255;
blue=[48 107 149]/255;
orange=[200 113 76]/255;

% Leave room for full river-shelf system names at left and the shared bar.
ax1=axes('Parent',fig,'Units','normalized', ...
    'Position',[.285 .19 .275 .635]);
ax2=axes('Parent',fig,'Units','normalized', ...
    'Position',[.604 .19 .275 .635]);
L=max(2.0,ceil(max(abs([ZA(:);ZD(:)]))*2)/2);
cm=divergingLocal(257);

yrTicks=[2010 2012 2014 2016 2019 2022];
yrPositions=arrayfun(@(yr)find(YEARS==yr,1),yrTicks);
markYears=[2019 2022];
markColors=[blue;orange];
kolymaRow=2;  % SYSTEMS{2} = Kolyma-East Siberian

for k=1:2
    if k==1
        ax=ax1; z=ZA;
    else
        ax=ax2; z=ZD;
    end
    imagesc(ax,z,[-L L]);
    colormap(ax,cm);
    set(ax,'YDir','normal','YTick',1:NS, ...
        'XTick',yrPositions,'XTickLabel',cellstr(string(yrTicks)), ...
        'TickLength',[0 0],'FontName','Arial','FontSize',8.6, ...
        'LineWidth',.7,'XColor',ink,'YColor',ink,'Box','on', ...
        'Layer','top');
    if k==1
        set(ax,'YTickLabel',SYSTEMS,'FontSize',8.3);
    else
        set(ax,'YTickLabel',repmat({''},1,NS));
    end
    xlim(ax,[.5 NY+.5]);ylim(ax,[.5 NS+.5]);
    xtickangle(ax,35);
    xlabel(ax,'Year','FontName','Arial','FontSize',9.2);

    % Two different colors identify the same Kolyma 2019/2022 case pair
    % already used in Figures 3 and 4; the data values are untouched.
    hold(ax,'on');
    for j=1:numel(markYears)
        ixYear=find(YEARS==markYears(j),1);
        assert(~isempty(ixYear),'Highlighted year missing.');
        rectangle(ax,'Position',[ixYear-.49 kolymaRow-.49 .98 .98], ...
            'EdgeColor',markColors(j,:),'LineWidth',1.7, ...
            'LineStyle','-','FaceColor','none');
    end
    hold(ax,'off');
end

% Panel tags, labels and a small case-year key on the shared whitespace.
text(ax1,-.015,1.125,'(a)','Units','normalized', ...
    'FontName','Arial','FontSize',11,'FontWeight','bold', ...
    'Color',ink,'Clipping','off','VerticalAlignment','bottom');
text(ax2,-.015,1.125,'(b)','Units','normalized', ...
    'FontName','Arial','FontSize',11,'FontWeight','bold', ...
    'Color',ink,'Clipping','off','VerticalAlignment','bottom');
text(ax1,.5,1.075,'April FWV','Units','normalized', ...
    'HorizontalAlignment','center','FontName','Arial', ...
    'FontSize',9.7,'Color',muted,'Clipping','off');
text(ax2,.5,1.075,'Seasonal FWV change','Interpreter','tex', ...
    'Units','normalized','HorizontalAlignment','center', ...
    'FontName','Arial','FontSize',9.7,'Color',muted,'Clipping','off');



% Colorbar fully inside canvas, with an unclipped title above the bar.
cb=colorbar(ax2,'eastoutside');
ax2.Position=[.604 .19 .275 .635]; % Restore axes after colorbar creation
cb.Units='normalized';
cb.Position=[.91 .27 .014 .45];
cb.FontName='Arial';cb.FontSize=8;cb.Color=ink;
cb.Label.String='Standardized anomaly (within system)';
cb.Label.FontName='Arial';cb.Label.FontSize=8;

drawnow;
exportgraphics(fig,fullfile(OUT,'figure7_FWV_StateAndChange.png'), ...
    'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,fullfile(OUT,'figure7_FWV_StateAndChange.pdf'), ...
    'ContentType','vector','BackgroundColor','white');
savefig(fig,fullfile(OUT,'Figure7_FWV_StateAndChange.fig'));
fprintf('Figure 7 saved to %s\n',OUT);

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

