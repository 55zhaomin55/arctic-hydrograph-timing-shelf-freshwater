%% FIGURE 7 | April initial freshwater storage and seasonal changes
% Phase-3 updated TOPAZ4B calculation; original two-panel heatmap styling retained.
% 2010-2023 April-September (84 monthly fields), 450-km mouth radius,
% 5-200 m bathymetry, upper 0-50 m, reference salinity 34.8.
% Primary integration: trapezoids between fixed-Z diagnostics plus local-linear
% extrapolation over the unresolved partial-bottom interval.
% Use the joint 84-month mask valid under both linear and constant-bottom closures.
% Anomalies are standardized separately within each river-shelf system.
% Seasonal FWV change is September minus April; it is not source-tagged river water.
clear;clc;close all;
cfg = openresearch_config();
OUT=fullfile(cfg.processedOutputRoot,'Figure7');if ~isfolder(OUT),mkdir(OUT);end
TOPAZ_DIR=cfg.topazDir;assert(isfolder(TOPAZ_DIR),'TOPAZ4 missing');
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
    REG(s).FWC_A=nan(numel(REG(s).ids),NT,'single'); % constant-bottom comparison
    REG(s).FWC_C=nan(numel(REG(s).ids),NT,'single'); % Phase-3 primary linear-bottom closure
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
            fwcA=calcFWCConstantBottom(sal,z,REG(s).bath,REG(s).wet,TOPAZ_SREF);
            fwcC=calcFWCLinearBottom(sal,z,REG(s).bath,REG(s).wet,TOPAZ_SREF);
            REG(s).FWC_A(:,t)=single(fwcA(REG(s).ids));
            REG(s).FWC_C(:,t)=single(fwcC(REG(s).ids));
            if READ_CURRENTS && mo>=5 && mo<=8
                nx=numel(ix);ny=numel(iy2);
                uu=double(ncread(fn,'vxo',[ix(1) iy2(1) 1 1],[nx ny 1 1]));
                vv=double(ncread(fn,'vyo',[ix(1) iy2(1) 1 1],[nx ny 1 1]));
                uu=reshape(uu,nx,ny);vv=reshape(vv,nx,ny);
                valid=isfinite(uu)&isfinite(vv)&abs(uu)<5&abs(vv)<5&...
                      isfinite(fwcC)&REG(s).wet;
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
FWV_Apr=nan(NY,NS);                 % primary: local-linear bottom closure
FWV_Apr_ConstantBottom=nan(NY,NS); % comparison closure
MONTHLY_TABLE=table();
COMMON_CELLS=zeros(NS,1);COMMON_AREA=nan(NS,1);

for s=1:NS
    FA=double(REG(s).FWC_A);
    FC=double(REG(s).FWC_C);

    % Joint 84-month mask used in the Phase-2/Phase-3 bottom-closure comparison.
    % A cell is retained only if all 84 monthly values are valid under BOTH
    % the constant-bottom and local-linear bottom closures.
    common=all(isfinite(FA),2)&all(isfinite(FC),2);
    COMMON_CELLS(s)=nnz(common);
    assert(COMMON_CELLS(s)>=TOPAZ_MIN_COMMON, ...
        '%s has too few joint 84-month TOPAZ cells.',SYSTEMS{s});

    pixArea=REG(s).area(REG(s).ids);
    stableArea=pixArea(common);
    COMMON_AREA(s)=sum(stableArea);

    valsA=sum(FA(common,:).*stableArea,1)/1000;
    valsC=sum(FC(common,:).*stableArea,1)/1000;

    for iy=1:NY
        aprId=find(TY==YEARS(iy)&TM==4);
        assert(numel(aprId)==1,'TOPAZ April indexing mismatch.');
        FWV_Apr_ConstantBottom(iy,s)=valsA(aprId);
        FWV_Apr(iy,s)=valsC(aprId);
    end

    tmp=table(repmat(string(SYSTEMS{s}),NT,1),TY,TM, ...
        valsA(:),valsC(:),repmat(COMMON_CELLS(s),NT,1), ...
        repmat(COMMON_AREA(s),NT,1), ...
        'VariableNames',{'System','Year','Month', ...
        'FWV_ConstantBottom_km3','FWV_LinearBottom_km3', ...
        'CommonCells84','CommonArea_km2'});
    MONTHLY_TABLE=[MONTHLY_TABLE;tmp]; %#ok<AGROW>

    fprintf('%-25s joint common cells=%d, area=%.0f km2; April FWV closure difference max=%.4f km3\n', ...
        SYSTEMS{s},COMMON_CELLS(s),COMMON_AREA(s), ...
        max(abs(valsC(1:6:end)-valsA(1:6:end))));
end

% Expected Phase-2/Phase-3 common-mask counts provide a strict provenance check.
expectedCommon=[489;1438;1241;2448];
assert(isequal(COMMON_CELLS,expectedCommon), ...
    ['Joint TOPAZ mask counts differ from the audited Phase-2/Phase-3 values. ' ...
     'Check TOPAZ source files, vertical closure, or validity rules.']);

MONTHLY_TABLE.Difference_km3= ...
    MONTHLY_TABLE.FWV_LinearBottom_km3-MONTHLY_TABLE.FWV_ConstantBottom_km3;
writetable(MONTHLY_TABLE,fullfile(OUT,'Figure7_TOPAZ4_FWV_monthly.csv'));

writetable(table(string(SYSTEMS(:)),COMMON_CELLS,COMMON_AREA, ...
    'VariableNames',{'System','CommonCells84','CommonArea_km2'}), ...
    fullfile(OUT,'Figure7_TOPAZ4_joint_mask_QC.csv'));

CLOSURE=MONTHLY_TABLE(:,{'System','Year','Month', ...
    'FWV_ConstantBottom_km3','FWV_LinearBottom_km3','Difference_km3'});
writetable(CLOSURE,fullfile(OUT,'Figure7_TOPAZ4_bottom_closure_sensitivity.csv'));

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
    FA=double(REG(s).FWC_A);
    ff=double(REG(s).FWC_C); % Phase-3 primary local-linear bottom closure
    good=all(isfinite(FA),2)&all(isfinite(ff),2); % joint 84-month mask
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
%% 7. The Cryosphere-style Figure 7: spring storage and seasonal change
% Calculation, masks, and annual standardization above are unchanged.
% Single-page-width composition; common diverging scale for both panels.
fig=figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[2 2 17.8 10.5],'InvertHardcopy','off');
ink=[43 53 61]/255;
muted=[94 105 115]/255;
blue=[48 107 149]/255;
orange=[200 113 76]/255;

% Compact two-panel layout with room for full system names and one colorbar.
ax1=axes('Parent',fig,'Units','normalized', ...
    'Position',[.245 .205 .285 .585]);
ax2=axes('Parent',fig,'Units','normalized', ...
    'Position',[.590 .205 .285 .585]);
L=max(2.5,ceil(max(abs([ZA(:);ZD(:)]))*2)/2);
cm=divergingLocal(257);

yrTicks=[2010 2012 2014 2016 2019 2022];
yrPositions=arrayfun(@(yr)find(YEARS==yr,1),yrTicks);
markYears=[2019 2022];
markColors=[blue;orange];
kolymaRow=2;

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
        'TickLength',[0 0],'FontName','Arial','FontSize',7.6, ...
        'LineWidth',.7,'XColor',ink,'YColor',ink,'Box','on', ...
        'Layer','top');
    if k==1
        set(ax,'YTickLabel',SYSTEMS,'FontSize',7.5);
    else
        set(ax,'YTickLabel',repmat({''},1,NS));
    end
    xlim(ax,[.5 NY+.5]);ylim(ax,[.5 NS+.5]);
    xtickangle(ax,35);
    xlabel(ax,'Year','FontName','Arial','FontSize',8.2,'Color',ink);

    % Outline the two Kolyma case-study years highlighted elsewhere.
    hold(ax,'on');
    for j=1:numel(markYears)
        ixYear=find(YEARS==markYears(j),1);
        assert(~isempty(ixYear),'Highlighted year missing.');
        rectangle(ax,'Position',[ixYear-.49 kolymaRow-.49 .98 .98], ...
            'EdgeColor',markColors(j,:),'LineWidth',1.35, ...
            'LineStyle','-','FaceColor','none');
    end
    hold(ax,'off');
end

% Panel labels and concise panel headings.
text(ax1,0,1.035,'(a)','Units','normalized', ...
    'FontName','Arial','FontSize',9.5,'FontWeight','bold', ...
    'Color',ink,'Clipping','off','VerticalAlignment','bottom');
text(ax2,0,1.035,'(b)','Units','normalized', ...
    'FontName','Arial','FontSize',9.5,'FontWeight','bold', ...
    'Color',ink,'Clipping','off','VerticalAlignment','bottom');
text(ax1,.5,1.055,'April FWV','Units','normalized', ...
    'HorizontalAlignment','center','FontName','Arial', ...
    'FontSize',8.5,'FontWeight','bold','Color',muted,'Clipping','off');
text(ax2,.5,1.055,'Apr–Sep FWV change','Units','normalized', ...
    'HorizontalAlignment','center','FontName','Arial', ...
    'FontSize',8.5,'FontWeight','bold','Color',muted,'Clipping','off');

% Compact key for the coloured outlines around the Kolyma case years.
annotation(fig,'textbox',[.5-0.07 .07 .105 .027], ...
    'String','Kolyma case:','EdgeColor','none','Color',ink, ...
    'FontName','Arial','FontSize',7.1,'HorizontalAlignment','right', ...
    'VerticalAlignment','middle','Margin',0);
annotation(fig,'rectangle',[.62-0.07 .076 .014 .018], ...
    'Color',blue,'LineWidth',1.25,'FaceColor','none');
annotation(fig,'textbox',[.637-0.07 .07 .035 .027], ...
    'String','2019','EdgeColor','none','Color',ink, ...
    'FontName','Arial','FontSize',7.1,'Margin',0,'VerticalAlignment','middle');
annotation(fig,'rectangle',[.675-0.07 .076 .014 .018], ...
    'Color',orange,'LineWidth',1.25,'FaceColor','none');
annotation(fig,'textbox',[.692-0.07 .07 .035 .027], ...
    'String','2022','EdgeColor','none','Color',ink, ...
    'FontName','Arial','FontSize',7.1,'Margin',0,'VerticalAlignment','middle');

% Shared colour bar.
cb=colorbar(ax2,'eastoutside');
ax2.Position=[.590 .205 .285 .585];
cb.Units='normalized';
cb.Position=[.910 .295 .014 .405];
cb.FontName='Arial';cb.FontSize=7.4;cb.Color=ink;cb.LineWidth=.6;
cb.Ticks=unique([-L 0 L]);
cb.Label.String='Standardized anomaly (per system)';
cb.Label.FontName='Arial';cb.Label.FontSize=7.4;cb.Label.Color=ink;

drawnow;
exportgraphics(fig,fullfile(OUT,'figure7_FWV_StateAndChange.png'), ...
    'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,fullfile(OUT,'figure7_FWV_StateAndChange.pdf'), ...
    'ContentType','vector','BackgroundColor','white');
savefig(fig,fullfile(OUT,'Figure7_FWV_StateAndChange.fig'));

% Concise caption; detailed processing remains in Methods.
fid=fopen(fullfile(OUT,'Figure7_caption_and_notes.txt'),'w');
assert(fid>=0,'Cannot write Figure 7 caption/notes.');
fprintf(fid,['Figure 7. Interannual variability in antecedent freshwater storage ' ...
    'and seasonal freshwater change during 2010–2023. (a) Standardized April ' ...
    'freshwater volume (FWV) anomalies. (b) Standardized April–September FWV ' ...
    'changes (September minus April). Anomalies are standardized separately ' ...
    'within each river–shelf system, and both panels share a common symmetric ' ...
    'colour scale. Coloured outlines identify the Kolyma case-study years ' ...
    '2019 (blue) and 2022 (orange). Seasonal changes represent net changes ' ...
    'in regional freshwater storage, not source-tagged river water.\n']);
fclose(fid);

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
function FWC=calcFWCConstantBottom(S,Z,H,wet,Sref)
% Phase-2 comparison closure:
% trapezoids on complete fixed-Z intervals, then constant deepest
% freshwater fraction over the unresolved partial-bottom interval.
    [nx,ny,nz]=size(S);
    FWC=zeros(nx,ny);
    valid=isfinite(S)&S>=0&S<=45;
    bad=wet&~valid(:,:,1);
    for iz=1:nz-1
        dz=max(0,min(H,Z(iz+1))-Z(iz));
        active=wet&dz>1e-8;
        full=active&H>=Z(iz+1)-1e-8;
        part=active&~full;
        a=S(:,:,iz);b=S(:,:,iz+1);
        va=valid(:,:,iz);vb=valid(:,:,iz+1);
        bad=bad|(full&~(va&vb))|(part&~va);
        ok=full&va&vb;
        FWC(ok)=FWC(ok)+(1-(a(ok)+b(ok))/(2*Sref)).*dz(ok);
        ok=part&va;
        FWC(ok)=FWC(ok)+(1-a(ok)/Sref).*dz(ok);
    end
    FWC(~(wet&~bad&H>0))=NaN;
end

function FWC=calcFWCLinearBottom(S,Z,H,wet,Sref)
% Phase-3 primary closure for the distributed fixed-Z TOPAZ product:
% trapezoids on complete intervals; linear extrapolation over the unresolved
% bottom tail from the two deepest valid fixed-Z samples above local bottom.
% No clipping or fallback is used if extrapolated salinity is outside 0-45.
    [nx,ny,nz]=size(S);
    FWC=zeros(nx,ny);
    valid=isfinite(S)&S>=0&S<=45;
    bad=wet&~valid(:,:,1);

    % Complete fixed-depth intervals.
    for iz=1:nz-1
        full=wet&H>=Z(iz+1)-1e-8;
        bad=bad|(full&~(valid(:,:,iz)&valid(:,:,iz+1)));
        ok=full&valid(:,:,iz)&valid(:,:,iz+1);
        a=S(:,:,iz);b=S(:,:,iz+1);
        FWC(ok)=FWC(ok)+(1-(a(ok)+b(ok))/(2*Sref))*(Z(iz+1)-Z(iz));
    end

    % Partial bottom interval.
    tailMissing=false(nx,ny);
    tailOut=false(nx,ny);
    for iz=2:nz-1
        tail=wet&H>Z(iz)+1e-8&H<Z(iz+1)-1e-8;
        have=valid(:,:,iz-1)&valid(:,:,iz);
        tailMissing=tailMissing|(tail&~have);
        delta=H-Z(iz);
        prev=S(:,:,iz-1);top=S(:,:,iz);
        gradient=(top-prev)/(Z(iz)-Z(iz-1));
        sBottom=top+gradient.*delta;
        physical=isfinite(sBottom)&sBottom>=0&sBottom<=45;
        tailOut=tailOut|(tail&have&~physical);
        ok=tail&have&physical;
        fTop=1-top/Sref;
        fBottom=1-sBottom/Sref;
        FWC(ok)=FWC(ok)+.5*(fTop(ok)+fBottom(ok)).*delta(ok);
    end

    bad=bad|tailMissing|tailOut;
    FWC(~(wet&~bad&H>0))=NaN;
end

function cm=divergingLocal(n)
  b=[53 106 155]/255;w=[.98 .98 .97];r=[190 100 78]/255;
  cm=interp1([1 (n+1)/2 n],[b;w;r],(1:n)');
end

