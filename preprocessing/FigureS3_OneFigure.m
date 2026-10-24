%% FigureS3_OneFigure.m
% One composite publication figure for Supplementary Figure S3.
% Input: Figure/Figure6/figure6_annual_original.csv
% Output: Figure/Supplementary/FigureS4
% Figure panels: (a,b) ridge-lambda sensitivity; (c,d) delete-one-year ranges.
% All lambda values are reported; lambda=2 remains the original primary setting.
% Delete-one-year ranges are sensitivity diagnostics, not confidence intervals.

clear; clc; close all;
CFG=openresearch_config();
IN=fullfile(CFG.outputRoot,'Figure6','figure6_annual_original.csv');
OUT=fullfile(CFG.outputRoot,'Supplementary','FigureS3');
if ~isfolder(OUT), mkdir(OUT); end
assert(isfile(IN),'Cannot find annual input CSV: %s',IN);
LAM=[0.1 0.5 1 2 5 10]; L0=2; MINN=9;
SYS={'Mackenzie-Beaufort';'Kolyma-East Siberian';'Lena-Laptev';'Ob-Yenisei-Kara'};
FULLNAMES={'Mackenzie-Beaufort','Kolyma-East Siberian', ...
    'Lena-Laptev','Ob-Yenisei-Kara'};
NS=4; NL=numel(LAM);
T=readtable(IN,'TextType','string');
need={'System','Year','SSS_Anomaly_PSU','Q_km3','WindU_mps','WindV_mps','AprilFWV_km3','TimingCentroid'};
for k=1:numel(need)
    assert(ismember(need{k},T.Properties.VariableNames),'Missing column %s. Found: %s',need{k},strjoin(T.Properties.VariableNames,', '));
end
T.System=canonSys(string(T.System));
for k=2:numel(need), vn=need{k}; if ~isnumeric(T.(vn)), T.(vn)=str2double(string(T.(vn))); end, end

% Common complete-case sample across all four compared models within each system.
D=cell(NS,1);
for s=1:NS
    A=T(T.System==string(SYS{s}),:);
    X=[A.SSS_Anomaly_PSU A.Q_km3 A.WindU_mps A.WindV_mps A.AprilFWV_km3 A.TimingCentroid];
    A=A(all(isfinite(X),2),:); A=sortrows(A,'Year');
    assert(height(A)>=MINN,'Only %d complete years for %s.',height(A),SYS{s});
    assert(numel(unique(A.Year))==height(A),'Duplicate years in %s.',SYS{s});
    D{s}=A; fprintf('%s: N=%d, %d-%d\n',SYS{s},height(A),min(A.Year),max(A.Year));
end

% Gain dimension: system x lambda x comparison. Comparison 1=no April FWV; 2=with April FWV.
FG=nan(NS,NL,2); RMSEgain=nan(NS,NL,2);
for s=1:NS
    for il=1:NL
        [g,rg]=gainCalc(D{s},LAM(il));
        FG(s,il,:)=reshape(g,1,1,2); RMSEgain(s,il,:)=reshape(rg,1,1,2);
    end
end

% Delete-one-year sensitivity at the original lambda=2.
il0=find(LAM==L0,1); dmin=nan(NS,2); dmax=dmin; dmed=dmin; signfrac=dmin;
Detail=table();
for s=1:NS
    A=D{s}; n=height(A); gd=nan(n,2); rd=nan(n,2);
    for i=1:n
        deleted=A.Year(i); B=A; B(i,:)=[];
        [gd(i,:),rd(i,:)]=gainCalc(B,L0);
        Detail=[Detail;table(string(SYS{s}),deleted,height(B),gd(i,1),gd(i,2),rd(i,1),rd(i,2), ...
          'VariableNames',{'System','DeletedYear','RemainingN','GainR2_WithoutApril','GainR2_WithApril','RMSEImprovement_WithoutApril','RMSEImprovement_WithApril'})]; %#ok<AGROW>
    end
    for j=1:2
        dmin(s,j)=min(gd(:,j)); dmax(s,j)=max(gd(:,j)); dmed(s,j)=median(gd(:,j));
        base=FG(s,il0,j);
        if base>0, signfrac(s,j)=mean(gd(:,j)>0); elseif base<0, signfrac(s,j)=mean(gd(:,j)<0); else, signfrac(s,j)=mean(gd(:,j)==0); end
    end
end

% Table S3: all ridge settings, plus deletion summaries at lambda=2.
Summary=table();
for s=1:NS
 for il=1:NL
    Summary=[Summary;table(string(SYS{s}),height(D{s}),LAM(il),FG(s,il,1),RMSEgain(s,il,1),FG(s,il,2),RMSEgain(s,il,2), ...
      dmin(s,1),dmax(s,1),signfrac(s,1),dmin(s,2),dmax(s,2),signfrac(s,2), ...
      'VariableNames',{'System','N','Lambda','GainR2_WithoutApril','RMSEImprovement_WithoutApril','GainR2_WithApril','RMSEImprovement_WithApril', ...
      'DeleteMin_WithoutApril_atLambda2','DeleteMax_WithoutApril_atLambda2','SameSignFraction_WithoutApril_atLambda2', ...
      'DeleteMin_WithApril_atLambda2','DeleteMax_WithApril_atLambda2','SameSignFraction_WithApril_atLambda2'})]; %#ok<AGROW>
 end
end
writetable(Summary,fullfile(OUT,'TableS3_RobustnessSummary.csv'));
writetable(Detail,fullfile(OUT,'TableS3_DeleteOneYearDetail.csv'));

% ONE composite figure, four panels.
C=[48 107 149;200 113 76;100 150 135;151 128 171]/255; ink=[40 51 60]/255; gray=[130 139 145]/255;
F=figure('Color','w','Renderer','painters','Units','centimeters','Position',[1 1 25.5 18]);
TL=tiledlayout(F,2,2,'TileSpacing','compact','Padding','compact');
% (a,b) Ridge sensitivity.
for j=1:2
    ax=nexttile(TL,j); hold(ax,'on');
    for s=1:NS, plot(ax,LAM,squeeze(FG(s,:,j)),'-o','Color',C(s,:),'MarkerFaceColor',C(s,:),'MarkerEdgeColor','w','LineWidth',1.25,'MarkerSize',4.5); end
    yline(ax,0,':','Color',gray,'LineWidth',1); xline(ax,L0,'--','Color',gray,'LineWidth',1);
    set(ax,'XScale','log','FontName','Arial','FontSize',8.5,'TickDir','out','Box','off','XColor',ink,'YColor',ink);
    xlabel(ax,'Ridge regularization parameter (lambda)'); ylabel(ax,'Incremental LOYO-CV R^2');
    if j==1, title(ax,'(a) Without April FWV','FontWeight','bold','Color',ink); else, title(ax,'(b) With April FWV','FontWeight','bold','Color',ink); end
    grid(ax,'on'); ax.GridAlpha=.12;
end
% Full system names are placed INSIDE panel (b), in a compact 2x2 legend.
% Use dummy handles on panel (b) so the legend does not occupy the figure top.
axLegend=nexttile(TL,2); hold(axLegend,'on'); h=gobjects(NS,1);
for s=1:NS
    h(s)=plot(axLegend,nan,nan,'-o','Color',C(s,:), ...
        'MarkerFaceColor',C(s,:),'MarkerEdgeColor','w','LineWidth',1.1);
end
lg=legend(axLegend,h,FULLNAMES,'Orientation','horizontal', ...
    'NumColumns',2,'Location','northwest','Box','off','FontSize',7);
lg.Color='white';
lg.AutoUpdate='off';

% (c,d) Delete-one-year ranges at lambda=2; points are full-sample gains.
for j=1:2
    ax=nexttile(TL,j+2); hold(ax,'on');
    for s=1:NS
        lo=dmin(s,j); hi=dmax(s,j); pt=FG(s,il0,j);
        plot(ax,[lo hi],[s s],'-','Color',C(s,:),'LineWidth',2);
        plot(ax,[lo lo],[s-.08 s+.08],'-','Color',C(s,:),'LineWidth',1.2);
        plot(ax,[hi hi],[s-.08 s+.08],'-','Color',C(s,:),'LineWidth',1.2);
        plot(ax,pt,s,'o','MarkerSize',6.5,'MarkerFaceColor',C(s,:),'MarkerEdgeColor','w');
        text(ax,pt,s-.18,sprintf('%+.2f',pt),'HorizontalAlignment','center','FontName','Arial','FontSize',8,'Color',ink);
    end
    xline(ax,0,':','Color',gray,'LineWidth',1);
    set(ax,'YDir','reverse','YTick',1:NS,'YTickLabel',FULLNAMES,'YLim',[.55 NS+.45],'FontName','Arial','FontSize',8.5,'TickDir','out','Box','off','XColor',ink,'YColor',ink);
    xlabel(ax,'Incremental LOYO-CV R^2');
    if j==1, title(ax,'(c) Year-deletion range: without April FWV','FontWeight','bold','Color',ink); else, title(ax,'(d) Year-deletion range: with April FWV','FontWeight','bold','Color',ink); end
    grid(ax,'on'); ax.GridAlpha=.12;
    vals=[FG(:,il0,j);dmin(:,j);dmax(:,j)]; lim=max(abs(vals)); if isempty(lim)||~isfinite(lim)||lim<.05, lim=.1; end; xlim(ax,[-1 1]*1.18*lim);
end
% title(TL,'Robustness of hydrograph-timing predictive gains','FontName','Arial','FontSize',11,'FontWeight','bold','Color',ink);
exportgraphics(F,fullfile(OUT,'FigureS3_Robustness.png'),'Resolution',600,'BackgroundColor','white');
exportgraphics(F,fullfile(OUT,'FigureS3_Robustness.pdf'),'ContentType','vector','BackgroundColor','white');
savefig(F,fullfile(OUT,'FigureS3_Robustness.fig'));
fprintf('\nOne composite figure saved in: %s\n',OUT);

%% Local functions
function [g,rg]=gainCalc(A,lambda)
    y=double(A.SSS_Anomaly_PSU(:)); q=double(A.Q_km3(:)); u=double(A.WindU_mps(:)); v=double(A.WindV_mps(:)); a=double(A.AprilFWV_km3(:)); t=double(A.TimingCentroid(:)); n=numel(y);
    p0=nan(n,1); p1=p0; p2=p0; p3=p0;
    for k=1:n
        tr=true(n,1); tr(k)=false;
        p0(k)=ridgePred([q(tr),u(tr),v(tr)],y(tr),[q(k),u(k),v(k)],lambda);
        p1(k)=ridgePred([q(tr),u(tr),v(tr),t(tr)],y(tr),[q(k),u(k),v(k),t(k)],lambda);
        p2(k)=ridgePred([q(tr),u(tr),v(tr),a(tr)],y(tr),[q(k),u(k),v(k),a(k)],lambda);
        p3(k)=ridgePred([q(tr),u(tr),v(tr),a(tr),t(tr)],y(tr),[q(k),u(k),v(k),a(k),t(k)],lambda);
    end
    r20=cvR2(y,p0); r21=cvR2(y,p1); r22=cvR2(y,p2); r23=cvR2(y,p3);
    g=[r21-r20,r23-r22];
    rg=[sqrt(mean((y-p0).^2))-sqrt(mean((y-p1).^2)),sqrt(mean((y-p2).^2))-sqrt(mean((y-p3).^2))];
end
function p=ridgePred(X,y,xt,lambda)
    y=double(y(:)); mu=mean(X,1); sd=std(X,0,1); sd(~isfinite(sd)|sd<1e-12)=1;
    Z=(X-mu)./sd; zt=(xt-mu)./sd; ym=mean(y);
    b=(Z'*Z+lambda*eye(size(Z,2)))\(Z'*(y-ym)); p=ym+zt*b;
end
function r=cvR2(y,p)
    y=double(y(:)); p=double(p(:)); den=sum((y-mean(y)).^2);
    if den<=0, r=NaN; else, r=1-sum((y-p).^2)/den; end
end
function s=canonSys(s)
    s=replace(s,["–","—","−"],"-"); s=replace(s," ","");
    for k=1:numel(s)
        x=lower(s(k));
        if contains(x,'mackenzie'), s(k)="Mackenzie-Beaufort";
        elseif contains(x,'kolyma'), s(k)="Kolyma-East Siberian";
        elseif contains(x,'lena'), s(k)="Lena-Laptev";
        elseif contains(x,'ob') && contains(x,'yenisei'), s(k)="Ob-Yenisei-Kara";
        end
    end
end
