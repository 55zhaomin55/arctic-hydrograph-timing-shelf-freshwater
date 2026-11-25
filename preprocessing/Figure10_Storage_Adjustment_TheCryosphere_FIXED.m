%% FIGURE 10 | Kolyma shelf storage and seasonal adjustment
% Phase-3 updated TOPAZ calculation; original three-panel figure design retained.
% TOPAZ4B monthly NetCDF 2010-2023; 450-km radius, 5-200 m shelf mask,
% upper 0-50 m FWC, reference salinity 34.8.
% Primary integration: trapezoids on fixed-Z intervals plus local-linear
% extrapolation over the unresolved partial-bottom interval.
% A joint 84-month mask is used: valid under BOTH linear and constant-bottom
% closures. The plotted curves use the Phase-3 primary linear-bottom closure.
% The September contrast is decomposed arithmetically, not causally attributed.
clear;clc;close all;
cfg = openresearch_config();
OUT=fullfile(cfg.processedOutputRoot,'Figure10');if ~isfolder(OUT),mkdir(OUT);end
TOPAZ=cfg.topazDir;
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
F_constant=nan(np,NT,'single'); % Phase-2 comparison closure
F_linear=nan(np,NT,'single');   % Phase-3 primary closure
for yridx=1:NY
 for mi=1:NM
  yr=YEARS(yridx);mo=MONTHS(mi);it=(yridx-1)*NM+mi;
  fn=locateTOPAZ(TOPAZ,yr,mo);
  s=readTOPAZcube(fn,'so',ix,iy,nz);
  fwcA=calcFWCConstantBottom(s,z,H,wet,SREF);
  fwcL=calcFWCLinearBottom(s,z,H,wet,SREF);
  F_constant(:,it)=single(fwcA(ids));
  F_linear(:,it)=single(fwcL(ids));
 end
 fprintf('Original TOPAZ: %d complete (%d/%d)\n',YEARS(yridx),yridx,NY);
end
% Use the joint 84-month footprint valid under both bottom closures.
common=all(isfinite(F_constant),2)&all(isfinite(F_linear),2);
nCommon=nnz(common);
assert(nCommon==1438, ...
 'Kolyma joint 84-month mask differs from the Phase-2/Phase-3 audited count (1438).');

idsLon=lon(ids);idsLat=lat(ids);
allCellsF=double(F_linear(common,:)); % Phase-3 primary
allCellsF_constant=double(F_constant(common,:));
pixArea=areaV(common);

FWV=sum(bsxfun(@times,allCellsF,pixArea),1)/1000;
FWV_constant=sum(bsxfun(@times,allCellsF_constant,pixArea),1)/1000;

AUG=6*(0:NY-1)+5;
climAug=mean(double(F_linear(common,AUG)),2);
mapDelta=cell(1,2);monthly=nan(NM,2);monthly_constant=nan(NM,2);
mapLon=idsLon(common);mapLat=idsLat(common);
for k=1:2
 j=find(YEARS==CASE(k),1);
 monthly(:,k)=FWV((j-1)*NM+(1:NM))';
 monthly_constant(:,k)=FWV_constant((j-1)*NM+(1:NM))';
 mapDelta{k}=double(F_linear(common,(j-1)*NM+5))-climAug;
end

fprintf('Kolyma joint 84-month cells = %d; area = %.1f km2\n', ...
    nCommon,sum(pixArea));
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

% Confirm the Phase-3 primary calculation against the independent audit.
assert(abs(D_Apr-(-120.833))<0.5 && ...
       abs(D_Season-(-5.859))<0.5 && ...
       abs(D_Sep-(-126.692))<0.5, ...
       ['Figure 10 primary decomposition differs from Phase-3 audited values. ' ...
        'Check the TOPAZ source, common mask and vertical integration.']);
assert(abs(identityResidual)<1e-8,'September FWV storage identity does not close.');

storageIdentity=table(2019,2022,caseApr(1),caseApr(2),D_Apr, ...
 caseChange(1),caseChange(2),D_Season,caseSep(1),caseSep(2),D_Sep, ...
 identityResidual,antecedentSharePct,seasonalSharePct, ...
 'VariableNames',{'Year1','Year2','AprilFWV_2019_km3','AprilFWV_2022_km3', ...
 'AprilDifference_2022minus2019_km3','SeasonalDeltaFWV_2019_km3', ...
 'SeasonalDeltaFWV_2022_km3','SeasonalDeltaDifference_2022minus2019_km3', ...
 'SeptemberFWV_2019_km3','SeptemberFWV_2022_km3', ...
 'SeptemberDifference_2022minus2019_km3','IdentityResidual_km3', ...
 'AprilContrastAlreadyPresent_pct','SeasonalDifferenceShare_pct'});
writetable(storageIdentity,fullfile(OUT,'Figure10_Kolyma_storage_identity.csv'));

% Save the alternative closure as a sensitivity check; do not plot both.
caseAprA=monthly_constant(1,:);caseSepA=monthly_constant(end,:);
caseChangeA=caseSepA-caseAprA;
D_Apr_A=caseAprA(2)-caseAprA(1);
D_Season_A=caseChangeA(2)-caseChangeA(1);
D_Sep_A=caseSepA(2)-caseSepA(1);
share_A=100*abs(D_Apr_A)/abs(D_Sep_A);

closureSensitivity=table( ...
    ["Constant-bottom";"Local-linear bottom"], ...
    [D_Apr_A;D_Apr],[D_Season_A;D_Season],[D_Sep_A;D_Sep], ...
    [share_A;antecedentSharePct], ...
    'VariableNames',{'BottomClosure','AprilDifference_km3', ...
    'SeasonalChangeDifference_km3','SeptemberDifference_km3', ...
    'AprilContrastAlreadyPresent_pct'});
writetable(closureSensitivity, ...
    fullfile(OUT,'Figure10_Kolyma_bottom_closure_sensitivity.csv'));

fprintf('Primary linear-bottom storage identity residual = %.8f km3\n',identityResidual);
fprintf('April contrast already present in April = %.2f%%; seasonal-change difference = %.2f%%.\n', ...
    antecedentSharePct,seasonalSharePct);

%% 3. THE CRYOSPHERE-STYLE FIGURE 10
% All calculations above are retained. The three panels are re-arranged
% as two upper time-series panels and one wide lower decomposition panel.
fig=figure('Color','w','Renderer','painters','Units','centimeters', ...
 'Position',[2 2 17.8 13.2],'InvertHardcopy','off');
INK=[43 53 63]/255;
GRAY=[125 133 140]/255;

% (a,b) Upper row: comparable monthly storage trajectories.
axA=axes('Parent',fig,'Units','normalized','Position',[.105 .575 .345 .285]);
axB=axes('Parent',fig,'Units','normalized','Position',[.565 .575 .345 .285]);
% (c) Lower row: full-width arithmetic decomposition.
axC=axes('Parent',fig,'Units','normalized','Position',[.145 .25 .735 .255]);

for aa=[axA axB axC]
 set(aa,'FontName','Arial','FontSize',7.6,'LineWidth',.7, ...
  'XColor',INK,'YColor',INK,'Box','off','TickDir','out', ...
  'Layer','top','GridAlpha',.14,'GridColor',[.82 .85 .87]);
 hold(aa,'on'); grid(aa,'on');
end

% (a) Absolute shelf FWV.
for k=1:2
 plot(axA,MONTHS,monthly(:,k),'-o','Color',COL(k,:), ...
  'MarkerFaceColor','w','MarkerSize',3.5,'LineWidth',1.35, ...
  'DisplayName',sprintf('%d',CASE(k)));
end
set(axA,'XTick',4:9,'XTickLabel',{'Apr','May','Jun','Jul','Aug','Sep'});
xlim(axA,[4 9]);
lo=min(monthly(:)); hi=max(monthly(:)); pad=max(8,.12*(hi-lo));
ylim(axA,[lo-pad/2 hi+pad]);
ylabel(axA,'Shelf FWV (km^3)','FontName','Arial','FontSize',8.0);
ytickformat(axA,'%.0f');
legend(axA,'Location','northwest','Box','off','FontName','Arial','FontSize',7.0);
text(axA,-.08,1.07,'(a)','Units','normalized','FontName','Arial', ...
 'FontSize',9.5,'FontWeight','bold','Color',INK,'Clipping','off');
title(axA,'Monthly freshwater volume','FontName','Arial','FontSize',8.2, ...
 'FontWeight','bold','Color',INK);

% (b) Net storage change relative to April.
for k=1:2
 plot(axB,MONTHS,monthly(:,k)-monthly(1,k),'-o','Color',COL(k,:), ...
  'MarkerFaceColor','w','MarkerSize',3.5,'LineWidth',1.35, ...
  'DisplayName',sprintf('%d',CASE(k)));
end
set(axB,'XTick',4:9,'XTickLabel',{'Apr','May','Jun','Jul','Aug','Sep'});
xlim(axB,[4 9]);
yline(axB,0,':','Color',GRAY,'LineWidth',.8,'HandleVisibility','off');
ylabel(axB,'FWV change since April (km^3)','FontName','Arial','FontSize',8.0);
text(axB,-.08,1.07,'(b)','Units','normalized','FontName','Arial', ...
 'FontSize',9.5,'FontWeight','bold','Color',INK,'Clipping','off');
title(axB,'Net seasonal storage change','FontName','Arial','FontSize',8.2, ...
 'FontWeight','bold','Color',INK);

% Label September endpoints without placing labels over the trajectories.
ylB=ylim(axB); yrange=max(eps,diff(ylB));
for k=1:2
 yy=caseChange(k);
 if k==1, dy=.045*yrange; else, dy=-.045*yrange; end
 text(axB,8.93,yy+dy,sprintf('%+.1f',yy), ...
  'Color',COL(k,:),'FontName','Arial','FontSize',7.0, ...
  'FontWeight','bold','HorizontalAlignment','right', ...
  'VerticalAlignment','middle','Clipping','on');
end
ylim(axB,[-50 110]);
% (c) Exact arithmetic decomposition of the September difference (2022-2019).
% This is an identity for the selected pair, not causal attribution.
xw=[1 2 3];
yStart=[0 D_Apr 0];
yEnd=[D_Apr D_Apr+D_Season D_Sep];
barColors=[COL(1,:);COL(2,:);INK];
for jj=1:3
 y0=min(yStart(jj),yEnd(jj)); hh=abs(yEnd(jj)-yStart(jj));
 patch(axC,[xw(jj)-.25 xw(jj)+.25 xw(jj)+.25 xw(jj)-.25], ...
  [y0 y0 y0+hh y0+hh],barColors(jj,:), ...
  'EdgeColor','w','LineWidth',.65,'HandleVisibility','off');
end
plot(axC,[1.25 1.75],[D_Apr D_Apr],'-','Color',GRAY, ...
 'LineWidth',.8,'HandleVisibility','off');
plot(axC,[2.25 2.75],[D_Apr+D_Season D_Apr+D_Season],'-', ...
 'Color',GRAY,'LineWidth',.8,'HandleVisibility','off');
yline(axC,0,'-','Color',GRAY,'LineWidth',.7,'HandleVisibility','off');
set(axC,'XTick',xw,'XTickLabel', ...
 {'April FWV difference','April–September change difference','September FWV difference'}, ...
 'FontName','Arial','FontSize',7.3);
xlim(axC,[.55 3.45]);
ylabel(axC,'Difference (km^3)', ...
 'FontName','Arial','FontSize',7.8);
maxAbs=max(abs([D_Apr D_Apr+D_Season D_Sep])); if maxAbs<1,maxAbs=1;end
ylim(axC,[-1.43*maxAbs .18*maxAbs]);

% Values are labelled as individual arithmetic components.
text(axC,1,D_Apr*.52,sprintf('%.1f%%',antecedentSharePct), ...
 'HorizontalAlignment','center','VerticalAlignment','middle', ...
 'FontName','Arial','FontSize',8.0,'FontWeight','bold', ...
 'Color','w','BackgroundColor',BLUE,'Margin',2);
text(axC,1,D_Apr-.035*maxAbs,sprintf('%+.1f',D_Apr), ...
 'HorizontalAlignment','center','VerticalAlignment','top', ...
 'FontName','Arial','FontSize',7.2,'FontWeight','bold','Color',INK);
text(axC,2,D_Apr+D_Season-.075*maxAbs,sprintf('%+.1f',D_Season), ...
 'HorizontalAlignment','center','VerticalAlignment','top', ...
 'FontName','Arial','FontSize',7.2,'FontWeight','bold','Color',INK);
text(axC,3,D_Sep-.035*maxAbs,sprintf('%+.1f',D_Sep), ...
 'HorizontalAlignment','center','VerticalAlignment','top', ...
 'FontName','Arial','FontSize',7.2,'FontWeight','bold','Color',INK);
text(axC,-.055,1.08,'(c)','Units','normalized','FontName','Arial', ...
 'FontSize',9.5,'FontWeight','bold','Color',INK,'Clipping','off');
title(axC,'Decomposition of the September FWV contrast', ...
 'FontName','Arial','FontSize',8.2,'FontWeight','bold','Color',INK);

drawnow;
exportgraphics(fig,fullfile(OUT,'Figure10_Storage_Adjustment.png'), ...
 'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,fullfile(OUT,'Figure10_Storage_Adjustment.pdf'), ...
 'ContentType','vector','BackgroundColor','white');
savefig(fig,fullfile(OUT,'Figure10_Storage_Adjustment.fig'));

fid=fopen(fullfile(OUT,'Figure10_caption.txt'),'w');
fprintf(fid,['Figure 10. Kolyma shelf freshwater storage in 2019 and 2022 and ' ...
 'the arithmetic decomposition of their September FWV contrast. (a) Monthly ' ...
 'shelf FWV. (b) Net FWV change relative to April. (c) Difference between ' ...
 '2022 and 2019 in April FWV, April–September net FWV change, and September ' ...
 'FWV. The April contrast accounts arithmetically for %.1f%% of the September ' ...
 'contrast in this year pair. All estimates use the Phase-3 local-linear ' ...
 'bottom closure and the joint 84-month valid-cell mask. This decomposition ' ...
 'is an exact storage identity, not causal attribution.\n'],antecedentSharePct);
fclose(fid);

fid=fopen(fullfile(OUT,'Figure10_storage_interpretation_notes.txt'),'w');
fprintf(fid,['September FWV difference = April FWV difference + difference in April–September net FWV change.\n', ...
 'For the selected 2019/2022 pair, %.2f%% of the September contrast was already present as an April storage contrast.\n', ...
 'The two years had April–September net FWV gains of %.3f and %.3f km3, respectively.\n', ...
 'The difference between these seasonal net gains was %.3f km3 (%.2f%% of the September contrast).\n', ...
 'FWV change is net regional storage change, not river-origin freshwater retention or export.\n', ...
 'This is an exact arithmetic decomposition for one selected year pair, not causal attribution.\n'], ...
 antecedentSharePct,caseChange(1),caseChange(2),D_Season,seasonalSharePct);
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
function FWC=calcFWCConstantBottom(S,Z,H,wet,Sref)
% Phase-2 comparison closure: trapezoids on complete fixed-Z intervals,
% with constant deepest freshwater fraction over the unresolved bottom tail.
    [nx,ny,nz]=size(S);FWC=zeros(nx,ny);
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
        good=full&va&vb;
        FWC(good)=FWC(good)+(1-(a(good)+b(good))/(2*Sref)).*dz(good);
        good=part&va;
        FWC(good)=FWC(good)+(1-a(good)/Sref).*dz(good);
    end
    FWC(~(wet&~bad&H>0))=NaN;
end

function FWC=calcFWCLinearBottom(S,Z,H,wet,Sref)
% Phase-3 primary closure: trapezoids on complete fixed-Z intervals and
% local-linear salinity extrapolation over the unresolved partial-bottom interval.
% No clipping or fallback is applied when extrapolated salinity is outside 0-45.
    [nx,ny,nz]=size(S);FWC=zeros(nx,ny);
    valid=isfinite(S)&S>=0&S<=45;
    bad=wet&~valid(:,:,1);

    for iz=1:nz-1
        full=wet&H>=Z(iz+1)-1e-8;
        bad=bad|(full&~(valid(:,:,iz)&valid(:,:,iz+1)));
        good=full&valid(:,:,iz)&valid(:,:,iz+1);
        a=S(:,:,iz);b=S(:,:,iz+1);
        FWC(good)=FWC(good)+(1-(a(good)+b(good))/(2*Sref))*(Z(iz+1)-Z(iz));
    end

    tailMissing=false(nx,ny);tailOut=false(nx,ny);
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
        good=tail&have&physical;
        fTop=1-top/Sref;fBottom=1-sBottom/Sref;
        FWC(good)=FWC(good)+.5*(fTop(good)+fBottom(good)).*delta(good);
    end

    bad=bad|tailMissing|tailOut;
    FWC(~(wet&~bad&H>0))=NaN;
end
