%% FIGURE 5 | REGIONAL DIFFERENCES IN HYDROGRAPH SHAPE
% JGR: Oceans | standalone original-data script, MATLAB R2020b+.
% Panels:
% (a) matched-year-pair monthly distribution difference (TVD)
% (b) matched-year-pair absolute discharge timing centroid difference
% (c) May-Aug monthly fractions: across-year mean and interannual IQR
%
% IMPORTANT:
% Matched pairs EXACTLY follow proposed Figure 3 eligibility:
% * 2010-2023, May-Aug Q relative difference <=5% (mean denominator)
% * <=10 years separating the paired years
% * each year has valid September ESA CCI observations on the fixed 450-km
%   persistent 60%-coverage footprint (>=12 valid pixels; >=45% coverage)
% * for each pair >=12 coincident satellite pixels
% Pairs may share the SAME years; they are NOT independent samples.
% Panel (c) uses unique eligible ArcticGRO years, not duplicated matched pairs.
% ESA CCI used for cohort alignment only; not to infer a shape-driven response.
% Revision: complete system names are plotted as TWO LINE TEXT OBJECTS.
% (Do not place "\n" in MATLAB XTickLabel: MATLAB splits tick labels.)
% All numeric products calculated from ORIGINAL ArcticGRO and ESA CCI files.
% No intermediate MAT, STEP outputs or old figure CSV are read.
clear; clc; close all;

%% 1. Paths and prespecified criteria
CFG = openresearch_config();
OUT = fullfile(CFG.outputRoot,'Figure5');
if ~isfolder(OUT),mkdir(OUT);end
RIVER = CFG.riverMat;
ESA = CFG.esaDir;
assert(isfile(RIVER),'Original ArcticGRO missing: %s',RIVER);
assert(isfolder(ESA),'Original ESA CCI folder missing: %s',ESA);
YEAR = (2010:2023)';NY=numel(YEAR);NS=4;NM=4;
MONTHS = 5:8;
REL_Q_MAX = .05;MAX_YEAR_GAP = 10;
RADIUS = 450;STABLE_FRACTION=.60;MIN_PIX=12;MIN_COVER=.45;
SYS = {'Mackenzie-Beaufort','Kolyma-East Siberian', ...
       'Lena-Laptev','Ob-Yenisei-Kara'};
GROUPS = {1,3,4,[5 6]};
MOUTH_LON = [-136.5 160 130 80 70];
MOUTH_LAT = [69.5 70 72 73 73];
COL=[48 107 149;200 113 76;100 150 135;151 128 171]/255;
INK=[42 52 61]/255;
MUTED=[107 117 125]/255;
GRID=[215 223 227]/255;
CASE=[2019 2022];

%% 2. Original river volumes and three shape dimensions
D=load(RIVER,'years','monthly_volume_km3','monthly_coverage','river_names');
assert(all(isfield(D,{'years','monthly_volume_km3','monthly_coverage','river_names'})), ...
    'ArcticGRO file is missing expected fields.');
expectedNames=["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"];
assert(isequal(lower(strip(string(D.river_names(:)))),lower(expectedNames)), ...
    'Original ArcticGRO columns are not in expected river ordering.');
assert(size(D.monthly_volume_km3,2)==12 && ...
       size(D.monthly_volume_km3,3)==6,'Unexpected monthly discharge array.');
Q=nan(NY,NS);
SHARE=nan(NY,NM,NS);
CENT=nan(NY,NS);
PEAK=nan(NY,NS);
for si=1:NS
    for iy=1:NY
        kk=find(double(D.years(:))==YEAR(iy));
        if numel(kk)~=1,continue;end
        rawQ=reshape(double(D.monthly_volume_km3(kk,MONTHS,GROUPS{si})),NM,[]);
        cover=reshape(double(D.monthly_coverage(kk,MONTHS,GROUPS{si})),NM,[]);
        if ~all(isfinite(rawQ(:))) || ~all(rawQ(:)>=0) || ...
           ~all(isfinite(cover(:))) || ~all(cover(:)>=1-1e-6)
            continue;
        end
        v=sum(rawQ,2);qTotal=sum(v);
        if qTotal<=0,continue;end
        h=v/qTotal;
        Q(iy,si)=qTotal;
        SHARE(iy,:,si)=h(:)';
        CENT(iy,si)=sum((1:NM)'.*h);
        PEAK(iy,si)=max(h);
    end
end

%% 3. September ESA CCI cohort eligibility: identical to Figure 3
G=readSeptemberOriginal(ESA,YEAR,MOUTH_LON,MOUTH_LAT,RADIUS);
S=double(G.sss);np=size(S,1);
assert(np>0 && size(S,2)==NY,'Unexpected ESA CCI September observations');
REF=false(np,NS);VALID=false(NY,NS);
ANN_SSS=nan(NY,NS);VALID_PIX=zeros(NY,NS);
PIXEL_CLIM=mean(S,2,'omitnan');
for si=1:NS
    REF(:,si)=G.roi(:,si)&sum(isfinite(S),2)>=ceil(STABLE_FRACTION*NY);
    nRef=nnz(REF(:,si));
    assert(nRef>=MIN_PIX,'Too few persistent ESA CCI pixels for %s',SYS{si});
    for iy=1:NY
        ok=REF(:,si)&isfinite(S(:,iy))&isfinite(PIXEL_CLIM);
        VALID_PIX(iy,si)=nnz(ok);
        VALID(iy,si)=nnz(ok)>=MIN_PIX && nnz(ok)/nRef>=MIN_COVER;
        if VALID(iy,si)
            ANN_SSS(iy,si)=mean(S(ok,iy)-PIXEL_CLIM(ok));
        end
    end
end

%% 4. Select Q-matched pairs and compute original shape differences
PAIR=table();
for si=1:NS
    for ia=1:NY-1
        for ib=ia+1:NY
            if YEAR(ib)-YEAR(ia)>MAX_YEAR_GAP || ...
               ~VALID(ia,si) || ~VALID(ib,si),continue;end
            if ~all(isfinite([Q(ia,si) Q(ib,si) ANN_SSS(ia,si) ANN_SSS(ib,si)]))
                continue;
            end
            relQ=abs(Q(ib,si)-Q(ia,si))/mean([Q(ia,si) Q(ib,si)]);
            if relQ>REL_Q_MAX,continue;end
            samePixels=REF(:,si)&isfinite(S(:,ia))&isfinite(S(:,ib));
            nSame=nnz(samePixels);
            if nSame<MIN_PIX,continue;end
            hA=reshape(SHARE(ia,:,si),NM,1);
            hB=reshape(SHARE(ib,:,si),NM,1);
            tvd=.5*sum(abs(hA-hB));
            timing=abs(CENT(ia,si)-CENT(ib,si));
            peakDiff=abs(PEAK(ia,si)-PEAK(ib,si));
            entry=table(si,string(SYS{si}),YEAR(ia),YEAR(ib), ...
                Q(ia,si),Q(ib,si),relQ,nSame,tvd,timing,peakDiff, ...
                'VariableNames',{'SystemIndex','System','YearA','YearB', ...
                'QA_km3','QB_km3','RelQDiff','CommonSSSPixels', ...
                'MonthlyTVD','AbsTimingMonths','AbsPeakMonthlyShare'});
            PAIR=[PAIR;entry]; %#ok<AGROW>
        end
    end
end
assert(height(PAIR)>0,'No matched pairs. Check input data and eligibility.');
writetable(PAIR,fullfile(OUT,'Figure5_matched_shape_pairs.csv'));

%% 5. Unique years: mean and interannual IQR for monthly shares
MEAN_SH=zeros(NS,NM)*NaN;
LOW_SH=MEAN_SH;
HIGH_SH=MEAN_SH;
COUNT=zeros(NS,1);
PAIRCOUNT=zeros(NS,1);
MED_TVD=nan(NS,1);
MED_TIM=nan(NS,1);
for si=1:NS
    hf=double(SHARE(:,:,si));
    eligible=all(isfinite(hf),2);
    COUNT(si)=nnz(eligible);
    assert(COUNT(si)>=8,'Insufficient unique years for %s',SYS{si});
    for m=1:NM
        values=hf(eligible,m);
        MEAN_SH(si,m)=mean(values);
        LOW_SH(si,m)=qLinear(values,.25);
        HIGH_SH(si,m)=qLinear(values,.75);
    end
    pp=PAIR(PAIR.SystemIndex==si,:);
    PAIRCOUNT(si)=height(pp);
    if ~isempty(pp)
        MED_TVD(si)=median(pp.MonthlyTVD);
        MED_TIM(si)=median(pp.AbsTimingMonths);
    end
    fprintf('%-25s : %2d independent years, %2d matched pairs, median TVD=%.3f, median timing=%.3f months\n', ...
        SYS{si},COUNT(si),PAIRCOUNT(si),MED_TVD(si),MED_TIM(si));
end

%% 6. Save numeric data tables / cohort checks
annualRows=table();
for si=1:NS
    hf=double(SHARE(:,:,si));
    new=table(repmat(string(SYS{si}),NY,1),YEAR,Q(:,si), ...
        hf(:,1),hf(:,2),hf(:,3),hf(:,4), ...
        CENT(:,si),PEAK(:,si),VALID(:,si),VALID_PIX(:,si), ...
        'VariableNames',{'System','Year','MayAugQ_km3', ...
        'MayShare','JuneShare','JulyShare','AugustShare', ...
        'Centroid_monthIndex','MaximumMonthlyShare', ...
        'ValidSeptemberSSS','SeptemberValidPixels'});
    annualRows=[annualRows;new]; %#ok<AGROW>
end
writetable(annualRows,fullfile(OUT,'Figure5_annual_shape.csv'));
SUM=table(string(SYS(:)),COUNT,PAIRCOUNT,MED_TVD,MED_TIM, ...
    'VariableNames',{'System','UniqueRiverYears','MatchedYearPairs', ...
    'MedianMonthlyTVD','MedianTimingDifference_months'});
writetable(SUM,fullfile(OUT,'Figure5_shape_summary.csv'));
monthlyRows=table();
MONTH_LABELS={'May','Jun','Jul','Aug'};
for si=1:NS
    for m=1:NM
        monthlyRows=[monthlyRows;table(string(SYS{si}),string(MONTH_LABELS{m}), ...
            MEAN_SH(si,m),LOW_SH(si,m),HIGH_SH(si,m), ...
            'VariableNames',{'System','Month','MeanShare','Q25','Q75'})]; %#ok<AGROW>
    end
end
writetable(monthlyRows,fullfile(OUT,'Figure5_monthly_climatology.csv'));

%% 7. Journal-style 3-panel layout
fig=figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[2 2 26.5 17.4]);
axA=axes('Parent',fig,'Position',[.090 .575 .388 .310]);
axB=axes('Parent',fig,'Position',[.595 .575 .360 .310]);
axC=axes('Parent',fig,'Position',[.090 .18 .865 .300]);
for ax=[axA axB axC]
    styleAx(ax,INK,GRID);
    hold(ax,'on');
end

% Top: pairwise differences. Small deterministic jitter, no random seed.
maxTVD=max(PAIR.MonthlyTVD);maxTiming=max(PAIR.AbsTimingMonths);
for si=1:NS
    pp=PAIR(PAIR.SystemIndex==si,:);
    if isempty(pp),continue;end
    n=height(pp);
    jitter=.095*sin((1:n)'*2.31+si*.4);
    scatter(axA,si+jitter,pp.MonthlyTVD,29, ...
        'MarkerFaceColor',COL(si,:),'MarkerEdgeColor','w', ...
        'LineWidth',.4,'MarkerFaceAlpha',.79);
    scatter(axB,si+jitter,pp.AbsTimingMonths,29, ...
        'MarkerFaceColor',COL(si,:),'MarkerEdgeColor','w', ...
        'LineWidth',.4,'MarkerFaceAlpha',.79);
    plot(axA,[si-.22 si+.22],[MED_TVD(si) MED_TVD(si)], ...
        '-','Color',INK,'LineWidth',2.0);
    plot(axB,[si-.22 si+.22],[MED_TIM(si) MED_TIM(si)], ...
        '-','Color',INK,'LineWidth',2.0);
end
% Explicitly mark the same 2019/2022 pair used in Figure 4.
selected=PAIR.SystemIndex==2 & PAIR.YearA==CASE(1) & PAIR.YearB==CASE(2);
assert(nnz(selected)==1, ...
    'Kolyma 2019/2022 pair missing from matched cohort; check Figure 3 QC.');
% Place highlighting circles at the EXACT jittered x positions of the pair.
ppK=PAIR(PAIR.SystemIndex==2,:);
idxK=find(ppK.YearA==CASE(1) & ppK.YearB==CASE(2));
xK=2+.095*sin(idxK*2.31+2*.4);
scatter(axA,xK,PAIR.MonthlyTVD(selected),95,'o', ...
    'MarkerFaceColor','none','MarkerEdgeColor',INK,'LineWidth',1.25);
scatter(axB,xK,PAIR.AbsTimingMonths(selected),95,'o', ...
    'MarkerFaceColor','none','MarkerEdgeColor',INK,'LineWidth',1.25);

% Two-line region names MUST be drawn with text objects, not XTickLabel.
% MATLAB interprets embedded newline characters in tick-label strings as
% separate tick labels in some releases, which shifts names between systems.
FULL_LABELS = { ...
    {'Mackenzie–','Beaufort'}, ...
    {'Kolyma–East','Siberian'}, ...
    {'Lena–','Laptev'}, ...
    {'Ob–Yenisei–','Kara'} ...
    };
for ax=[axA axB]
    set(ax,'XTick',1:NS,'XTickLabel',{}, ...
        'XLim',[.52 NS+.48],'FontSize',8.5);
    for si=1:NS
        xn=(si-.52)/(NS+.48-.52);  % position in normalized coordinates
        text(ax,xn,-.060,FULL_LABELS{si},'Units','normalized', ...
            'HorizontalAlignment','center','VerticalAlignment','top', ...
            'FontName','Arial','FontSize',8.2,'Color',INK, ...
            'Interpreter','none','Clipping','off');
    end
end
ylim(axA,[0 max(.13,maxTVD*1.28)]);
ylim(axB,[0 max(.25,maxTiming*1.28)]);
ylabel(axA,'Monthly-distribution difference (TVD)');
ylabel(axB,'Absolute temporal-centroid difference (months)');
for si=1:NS
    limA=ylim(axA);limB=ylim(axB);
    text(axA,si,limA(2)*.94,sprintf('n = %d',PAIRCOUNT(si)), ...
        'HorizontalAlignment','center','Color',MUTED,'FontSize',8);
    text(axB,si,limB(2)*.94,sprintf('n = %d',PAIRCOUNT(si)), ...
        'HorizontalAlignment','center','Color',MUTED,'FontSize',8);
end

% Bottom: unique-year climatological mean and interannual 25th-75th range.
x=1:4;hc=gobjects(NS,1);
for si=1:NS
    low=LOW_SH(si,:);high=HIGH_SH(si,:);
    patch(axC,[x fliplr(x)],[low fliplr(high)],COL(si,:), ...
        'FaceAlpha',.105,'EdgeColor','none','HandleVisibility','off');
end
for si=1:NS
    hc(si)=plot(axC,x,MEAN_SH(si,:),'-o','Color',COL(si,:), ...
        'LineWidth',1.75,'MarkerSize',4.9,'MarkerFaceColor','w');
end
set(axC,'XTick',1:4,'XTickLabel',{'May','Jun','Jul','Aug'}, ...
    'XLim',[1 4], 'YLim',[0 max(.62,max(HIGH_SH(:))*.12+max(HIGH_SH(:)))]);
ylabel(axC,'Fraction of May–August volume');
xlabel(axC,'Month');
% Two-column compact legend, placed within the unused upper-right
% portion of panel (c), above the July/August curves.
posC=axC.Position;
lgd=legend(axC,hc,SYS,'Location','none','NumColumns',2, ...
    'Box','off','FontName','Arial','FontSize',7.7);
lgd.Units='normalized';
lgd.Position=[.43 .35 .56 .095];
axC.Position=posC; % legend must not resize the plotting area

panelTag(axA,'(a)',INK);panelTag(axB,'(b)',INK);panelTag(axC,'(c)',INK);
drawnow;
exportgraphics(fig,fullfile(OUT,'Figure5.png'),'Resolution',600, ...
    'BackgroundColor','white');
savefig(fig,fullfile(OUT,'Figure5.fig'));


fid=fopen(fullfile(OUT,'Figure5_statistics.txt'),'w');
assert(fid>=0,'Cannot write Figure 5 statistics.');
fprintf(fid,'Q-pair criteria: <=%.1f%% relative Q difference; year separation <=%d; ESA September QC fixed 450 km\n', ...
    REL_Q_MAX*100,MAX_YEAR_GAP);
fprintf(fid,'Pair counts are not numbers of independent years; pairs can overlap in years.\n');
fprintf(fid,'Horizontal black lines in (a,b): pair medians.\n');
fprintf(fid,'Hollow markers in (a,b): Kolyma 2019-2022.\n');
fprintf(fid,'Panel (c): unique 2010-2023 complete ArcticGRO years, mean and IQR.\n');
for si=1:NS
    fprintf(fid,'%s: %d unique years, %d pairs; med TVD %.5f; med timing %.5f months\n', ...
        SYS{si},COUNT(si),PAIRCOUNT(si),MED_TVD(si),MED_TIM(si));
end
fclose(fid);
fprintf('Figure5 complete: %d Q-matched year pairs.\n',height(PAIR));

%% LOCAL FUNCTIONS (standalone)
function G=readSeptemberOriginal(folder,years,mlon,mlat,radius)
    sample=dir(fullfile(folder,'2010','*-20100915-fv5.5.nc'));
    assert(numel(sample)==1, ...
        'Original ESA CCI fv5.5 September 2010 sample missing/ambiguous.');
    f=fullfile(sample(1).folder,sample(1).name);
    lon=double(ncread(f,'lon'));lat=double(ncread(f,'lat'));
    assert(isequal(size(lon),size(lat)),'ESA CCI longitude/latitude mismatch');
    [nx,ny]=size(lon);
    roi=false(nx,ny,4);
    for si=1:3
        roi(:,:,si)=geoRadius(lon,lat,mlon(si),mlat(si),radius);
    end
    roi(:,:,4)=geoRadius(lon,lat,mlon(4),mlat(4),radius) | ...
               geoRadius(lon,lat,mlon(5),mlat(5),radius);
    ids=find(any(roi,3)&isfinite(lon)&isfinite(lat));
    G.roi=false(numel(ids),4);
    for si=1:4, m=roi(:,:,si);G.roi(:,si)=m(ids);end
    G.sss=nan(numel(ids),numel(years),'single');
    for iy=1:numel(years)
        yr=years(iy);
        ff=dir(fullfile(folder,sprintf('%04d',yr), ...
            sprintf('*-%04d0915-fv5.5.nc',yr)));
        if numel(ff)~=1
            warning('ESA CCI Sep %04d missing/ambiguous: marked as no data',yr);
            continue;
        end
        fn=fullfile(ff(1).folder,ff(1).name);
        tt=double(ncread(fn,'time'));
        dt=datetime(1970,1,1)+days(tt(1));
        assert(year(dt)==yr && month(dt)==9,'ESA CCI time mismatch %s',fn);
        rr=@(name)reshape(double(ncread(fn,name)),nx,ny);
        z=rr('sss');q1=rr('sss_qc');q2=rr('isc_qc');q3=rr('lsc_qc');
        ok=isfinite(z)&z>=0&z<=45 & q1==0&q2==0&q3==0;
        vals=z(ids);vals(~ok(ids))=NaN;
        G.sss(:,iy)=single(vals);
        fprintf('ESA CCI September QC completed: %04d\n',yr);
    end
end
function mask=geoRadius(lon,lat,lon0,lat0,km)
    dl=mod(lon-lon0+180,360)-180;
    a=sind((lat-lat0)/2).^2 + ...
      cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    mask=2*6371*asin(sqrt(max(0,min(1,a))))<=km;
end
function q=qLinear(v,p)
    v=sort(v(isfinite(v)));
    assert(~isempty(v),'Empty quantile sample');
    z=1+(numel(v)-1)*p;
    lo=floor(z);hi=ceil(z);
    q=v(lo)+(z-lo)*(v(hi)-v(lo));
end
function styleAx(ax,ink,gridCol)
    set(ax,'FontName','Arial','FontSize',8.8,'LineWidth',.8, ...
        'TickDir','out','Box','off','XColor',ink,'YColor',ink, ...
        'GridColor',gridCol,'GridAlpha',.32,'Layer','top');
    grid(ax,'on');
end
function panelTag(ax,label,ink)
    text(ax,0,1.035,label,'Units','normalized', ...
        'FontName','Arial','FontSize',11.5,'FontWeight','bold', ...
        'Color',ink,'VerticalAlignment','bottom','Clipping','off');
end
