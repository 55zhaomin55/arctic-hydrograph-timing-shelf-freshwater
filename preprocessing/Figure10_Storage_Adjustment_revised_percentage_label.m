%% FIGURE 10 | Kolyma shelf storage and seasonal adjustment
% Recalculate shelf FWC/FWV from original monthly TOPAZ4 NetCDF files.
% ORIGINAL monthly TOPAZ4 NetCDF 2010-2023, not saved steps / previous CSV.
% 5-200m bathymetric mask within 450km, 0-50m FWC (Sref=34.8).
% 84-month fixed valid cells for BOTH FWV curves and August pixel anomalies.
% This figure quantifies storage differences, not river-origin freshwater fate.
clear;clc;close all;
CFG=openresearch_config();
OUT=fullfile(CFG.outputRoot,'Figure10');if ~isfolder(OUT),mkdir(OUT);end
TOPAZ=CFG.topazDir;
assert(isfolder(TOPAZ),'TOPAZ folder absent');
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
wetAll=isfinite(lonAll)&isfinite(latAll)&isfinite(bathAll)&...
 bathAll>=MIN_BATH&bathAll<=MAX_BATH & dAll<=RADIUS;
[ii,jj]=find(wetAll);assert(~isempty(ii),'No Kolyma shelf cells');
ix=max(1,min(ii)-1):min(size(wetAll,1),max(ii)+1);
iy=max(1,min(jj)-1):min(size(wetAll,2),max(jj)+1);
nx=numel(ix);ny=numel(iy);
lon=lonAll(ix,iy);lat=latAll(ix,iy);wet=wetAll(ix,iy);
H=min(bathAll(ix,iy),MAX_DEPTH);ids=find(wet);np=numel(ids);
areaGrid=abs(median(diff(xx))*median(diff(yy)))*10000.*...
 ((1+sind(lat))/2).^2;
areaV=areaGrid(ids);
F=nan(np,NT,'single');
for yridx=1:NY
 for mi=1:NM
  yr=YEARS(yridx);mo=MONTHS(mi);it=(yridx-1)*NM+mi;
  fn=locateTOPAZ(TOPAZ,yr,mo);
  s=readTOPAZcube(fn,'so',ix,iy,nz);
  fwc=calcFWC(s,z,H,wet,SREF);
  F(:,it)=single(fwc(ids));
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
%% 2. MONTHLY FWV AND STORAGE DIFFERENCE DECOMPOSITION
rows=table();
for j=1:NY
 for mi=1:NM
  rows=[rows;table(YEARS(j),MONTHS(mi),FWV((j-1)*NM+mi), ...
   'VariableNames',{'Year','Month','FWV_km3'})]; %#ok<AGROW>
 end
end
writetable(rows,fullfile(OUT,'Figure10_Kolyma_monthly_FWV.csv'));

caseApr=monthly(1,:);caseSep=monthly(end,:);
caseChange=caseSep-caseApr;
% All differences use the same sign convention: 2022 minus 2019.
D_Apr=caseApr(2)-caseApr(1);
D_Season=caseChange(2)-caseChange(1);
D_Sep=caseSep(2)-caseSep(1);
identityResidual=D_Sep-(D_Apr+D_Season);
if abs(D_Sep)>eps
    antecedentSharePct=100*abs(D_Apr)/abs(D_Sep);
    seasonalSharePct=100*abs(D_Season)/abs(D_Sep);
else
    antecedentSharePct=NaN;
    seasonalSharePct=NaN;
end
storageIdentity=table(2019,2022,caseApr(1),caseApr(2),D_Apr, ...
 caseChange(1),caseChange(2),D_Season,caseSep(1),caseSep(2),D_Sep,identityResidual, ...
 'VariableNames',{'Year1','Year2','AprilFWV_2019_km3','AprilFWV_2022_km3', ...
 'AprilDifference_2022minus2019_km3','SeasonalDeltaFWV_2019_km3', ...
 'SeasonalDeltaFWV_2022_km3','SeasonalDeltaDifference_2022minus2019_km3', ...
 'SeptemberFWV_2019_km3','SeptemberFWV_2022_km3', ...
 'SeptemberDifference_2022minus2019_km3','IdentityResidual_km3'});
writetable(storageIdentity,fullfile(OUT,'Figure10_Kolyma_storage_identity.csv'));
fprintf('Storage identity residual = %.8f km^3\n',identityResidual);
fprintf('April difference accounts for %.2f%% of the September contrast; seasonal-change difference accounts for %.2f%%.\n', ...
    antecedentSharePct,seasonalSharePct);

%% 3. FIGURE 10: STORAGE STATE, SEASONAL ADJUSTMENT, AND DECOMPOSITION
fig=figure('Color','w','Renderer','painters','Units','centimeters', ...
 'Position',[2 2 25.5 10.8]);
INK=[43 53 63]/255;
axA=axes('Parent',fig,'Units','normalized','Position',[.060 .20 .255 .69]);
axB=axes('Parent',fig,'Units','normalized','Position',[.385 .20 .245 .69]);
axC=axes('Parent',fig,'Units','normalized','Position',[.705 .20 .255 .69]);
for aa=[axA axB axC]
 set(aa,'FontName','Arial','FontSize',8.5,'LineWidth',.8, ...
  'XColor',INK,'YColor',INK,'Box','off','TickDir','out','Layer','top');
 hold(aa,'on');
end
% (a) Absolute shelf FWV.
for k=1:2
 plot(axA,MONTHS,monthly(:,k),'-o','Color',COL(k,:), ...
  'MarkerFaceColor','w','MarkerSize',3.6,'LineWidth',1.5, ...
  'DisplayName',sprintf('%d',CASE(k)));
end
set(axA,'XTick',4:9,'XTickLabel',{'Apr','May','Jun','Jul','Aug','Sep'});
xlim(axA,[4 9]);lo=min(monthly(:));hi=max(monthly(:));pad=max(8,.12*(hi-lo));
ylim(axA,[lo-pad/2 hi+pad]);ylabel(axA,'Shelf FWV (km^3)');
ytickformat(axA,'%.0f');legend(axA,'Location','northwest','Box','off','FontSize',7.5);
grid(axA,'on');axA.GridAlpha=.12;
text(axA,0,1.045,'(a)','Units','normalized','FontSize',10,'FontWeight','bold','Clipping','off');

% (b) Seasonal net storage change relative to April (former Figure 8c).
for k=1:2
 plot(axB,MONTHS,monthly(:,k)-monthly(1,k),'-o','Color',COL(k,:), ...
  'MarkerFaceColor','w','MarkerSize',3.6,'LineWidth',1.5, ...
  'DisplayName',sprintf('%d',CASE(k)));
end
set(axB,'XTick',4:9,'XTickLabel',{'Apr','May','Jun','Jul','Aug','Sep'});
xlim(axB,[4 9]);yline(axB,0,':','Color',[.55 .58 .61], ...
 'HandleVisibility','off');
ylabel(axB,'FWV change since April (km^3)');
% legend(axB,'Location','northwest','Box','off','FontSize',7.5);
grid(axB,'on');axB.GridAlpha=.12;
text(axB,0,1.045,'(b)','Units','normalized','FontSize',10,'FontWeight','bold','Clipping','off');

% (c) Waterfall decomposition of the September difference (2022 minus 2019).
% Bar 1: April-state difference. Bar 2: additional seasonal-change difference.
% Bar 3: September-state difference (= bar 1 + bar 2).
% This is an exact storage identity, not causal attribution to a process.
xw=[1 2 3];
yStart=[0 D_Apr 0];
yEnd=[D_Apr D_Apr+D_Season D_Sep];
barColors=[COL(1,:);COL(2,:);INK];
hold(axC,'on');
for jj=1:3
    y0=min(yStart(jj),yEnd(jj));
    hh=abs(yEnd(jj)-yStart(jj));
    patch(axC,[xw(jj)-.29 xw(jj)+.29 xw(jj)+.29 xw(jj)-.29], ...
        [y0 y0 y0+hh y0+hh],barColors(jj,:), ...
        'EdgeColor','w','LineWidth',.65,'HandleVisibility','off');
end
% Connect the two incremental contributions to show the cumulative total.
plot(axC,[1.29 1.71],[D_Apr D_Apr],'-','Color',[.40 .43 .46], ...
    'LineWidth',.9,'HandleVisibility','off');
plot(axC,[2.29 2.71],[D_Apr+D_Season D_Apr+D_Season],'-', ...
    'Color',[.40 .43 .46],'LineWidth',.9,'HandleVisibility','off');
yline(axC,0,'-','Color',[.50 .53 .56],'LineWidth',.7,'HandleVisibility','off');
set(axC,'XTick',xw,'XTickLabel',{'April FWV','Apr–Sep change','September FWV'}, ...
    'FontName','Arial','FontSize',8.5);
xtickangle(axC,12);
ylabel(axC,'Difference (2022 - 2019; km^3)');
maxAbs=max(abs([D_Apr D_Apr+D_Season D_Sep]));if maxAbs<1,maxAbs=1;end
ylim(axC,[-1.30*maxAbs 1.20*maxAbs]);
labelValues=[D_Apr D_Season D_Sep];
labelY=[D_Apr, D_Apr+D_Season, D_Sep];
for jj=1:3
    % For the small seasonal increment, place its contribution label just
    % beyond the segment endpoint so it is not confused with cumulative total.
    if jj==2
        vv=labelValues(jj);
        if vv<0
            yText=labelY(jj)-.065*maxAbs; va='top';
        else
            yText=labelY(jj)+.065*maxAbs; va='bottom';
        end
    else
        vv=labelValues(jj);
        if vv>=0, yText=labelY(jj)+.035*maxAbs; va='bottom';
        else, yText=labelY(jj)-.035*maxAbs; va='top'; end
    end
    text(axC,xw(jj),yText,sprintf('%+.1f',vv), ...
        'HorizontalAlignment','center','VerticalAlignment',va, ...
        'FontName','Arial','FontSize',7.5,'FontWeight','bold','Color',INK);
end
grid(axC,'on');axC.GridAlpha=.12;
text(axC,0,1.045,'(c)','Units','normalized','FontSize',10,'FontWeight','bold','Clipping','off');

% Compact annotation: share of the September contrast already present in April.
% Place it beside the April-state bar rather than as a sentence across the panel.
if isfinite(antecedentSharePct)
    text(axC,1.00,D_Apr*0.78,sprintf('%.1f%%',antecedentSharePct), ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontName','Arial','FontSize',8.5,'FontWeight','bold', ...
        'Color','w','BackgroundColor',BLUE,'Margin',2, ...
        'Clipping','on');
end

drawnow;
exportgraphics(fig,fullfile(OUT,'Figure10_Storage_Adjustment.png'),'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,fullfile(OUT,'Figure10_Storage_Adjustment.pdf'),'ContentType','vector','BackgroundColor','white');
savefig(fig,fullfile(OUT,'Figure10_Storage_Adjustment.fig'));
fid=fopen(fullfile(OUT,'Figure10_storage_interpretation_notes.txt'),'w');
fprintf(fid,['September FWV difference = April FWV difference + difference in April-September net FWV change.\n', ...
 'April contribution to absolute September contrast: %.2f%%.\n', ...
 'Seasonal-change contribution to absolute September contrast: %.2f%%.\n', ...
 'FWV change is net storage change, not river-origin freshwater retention or export.\n', ...
 'This decomposition is arithmetic, not proof of a physical causal mechanism.\n'], ...
 antecedentSharePct,seasonalSharePct);
fclose(fid);
fprintf('Figure 10 saved to %s\n',OUT);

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
