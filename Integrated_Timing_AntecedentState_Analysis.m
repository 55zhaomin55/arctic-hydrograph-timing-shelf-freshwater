%% INTEGRATE HYDROGRAPH TIMING AND ANTECEDENT SHELF FRESHWATER STATE
% This analysis explicitly links the two existing research lines:
% (1) matched May-August river-input volumes but different hydrograph shapes;
% (2) antecedent April shelf freshwater inventory and its persistence.
%
% It uses existing processed CSV files only. No NetCDF is reprocessed.
%
% MAIN TEST:
% For monthly shelf freshwater volume (FWV), does the timing of river input
% BEFORE the target month provide additional LOYO-CV predictive information
% after accounting for (i) cumulative river input before the target month,
% (ii) the April shelf freshwater inventory, and (iii) year?
%
% Primary response: absolute monthly FWV.
% Secondary response: FWV change from April. Because April FWV appears both
% in the predictor set and in this change score, this is a sensitivity
% analysis subject to mathematical coupling/regression-to-the-mean concerns.
%
% Target months: July, August, September.
% Prior hydrograph centroid is calculated only from complete months
% May...(target month - 1), avoiding use of target-month/future discharge.
%
% September-specific wind sensitivity:
% for September only, May-August ERA5 wind components are added to the
% baseline because they precede the September target. Do NOT use the
% May-August seasonal wind mean for July/August targets (future leakage).
%
% Pairwise matched-year analysis:
% uses the existing Q-matched pairs (relative May-Aug Q difference <=5%).
% Pairs share years and are NOT independent. Pair classifications are
% exploratory diagnostics, not independent-sample hypothesis tests.
%
% Run from the repository root, alongside openresearch_config.m.

clear; clc; close all;

%% 0. Paths and settings
cfg = openresearch_config();

fPairs = fullfile(fullfile(cfg.repoRoot,'data','reference','integrated-timing-state'),'Figure3','Figure3_matched_pairs.csv');
fAnnual = fullfile(fullfile(cfg.repoRoot,'data','reference','integrated-timing-state'),'Figure8','Figure8_river_and_storage_annual.csv');
fMonthly = fullfile(fullfile(cfg.repoRoot,'data','reference','integrated-timing-state'),'Figure8','Figure8_river_FWV_current_monthly.csv');
fSSSAnnual = fullfile(fullfile(cfg.repoRoot,'data','reference','integrated-timing-state'),'Figure6','figure6_annual_original.csv');
fSSSScores = fullfile(fullfile(cfg.repoRoot,'data','reference','integrated-timing-state'),'Figure6','figure6_model_scores.csv');

required = {fPairs,fAnnual,fMonthly,fSSSAnnual,fSSSScores};
for k=1:numel(required)
    assert(isfile(required{k}),'Required processed file not found: %s',required{k});
end

OUT = fullfile(cfg.processedOutputRoot,'IntegratedTimingState');
if ~isfolder(OUT), mkdir(OUT); end

SYSTEMS = ["Mackenzie-Beaufort";"Kolyma-East Siberian"; ...
           "Lena-Laptev";"Ob-Yenisei-Kara"];
TARGET_MONTHS = [7 8 9];
LAMBDA_PRIMARY = 2;
LAMBDA_GRID = [0.1 0.5 1 2 5 10];

% Exploratory pair-classification thresholds.
% These thresholds only identify illustrative contrasts; they are not
% significance thresholds and should be varied in sensitivity checks.
APRIL_SIMILAR_PCT = 2.0;     % |relative April FWV difference| <= 2%
APRIL_DIFFERENT_PCT = 8.0;   % |relative April FWV difference| >= 8%
TVD_DIFFERENT = 0.12;        % marked hydrograph-shape contrast
TVD_SIMILAR = 0.06;          % relatively similar monthly distributions

%% 1. Read existing processed products
P = readtable(fPairs,'TextType','string');
A = readtable(fAnnual,'TextType','string');
M = readtable(fMonthly,'TextType','string');
S = readtable(fSSSAnnual,'TextType','string');
SM = readtable(fSSSScores,'TextType','string');

% Check the essential columns before calculations.
needVars(P,{'System','YearA','YearB','RelQDiff','SSSDiff_PSU','AbsSSSDiff_PSU'});
needVars(A,{'System','Year','MayAugRiverQ_km3','TimingCentroid_MonthIndex', ...
    'AprilFWV_km3','SeptemberFWV_km3','SeasonalDeltaFWV_km3'});
needVars(M,{'System','Year','Month','FWV_km3','DeltaFWV_fromApril_km3', ...
    'CumulativeRiverQ_sinceMay_km3','MonthlyRiverQ_km3'});
needVars(S,{'System','Year','SSS_Anomaly_PSU','Q_km3','WindU_mps', ...
    'WindV_mps','AprilFWV_km3','TimingCentroid'});
needVars(SM,{'System','ModelIndex','N','CV_R2','RMSE_PSU'});

%% 2. Monthly sequential LOYO-CV models
% M0: Qpre + Year
% Mstate: Qpre + Year + April FWV
% Mtiming: Qpre + Year + prior hydrograph centroid
% Mjoint: Qpre + Year + April FWV + prior hydrograph centroid
%
% The key quantity is:
%   Delta CV-R2 timing|state = CV-R2(Mjoint) - CV-R2(Mstate)
%
% This is an incremental predictive contribution, not a physical interaction
% coefficient and not a causal effect.

PRIMARY_ROWS = cell(0,17);
LAMBDA_ROWS = cell(0,9);
DELETE_ROWS = cell(0,9);
PRED_ROWS = cell(0,12);
SEPT_WIND_ROWS = cell(0,12);

for isys=1:numel(SYSTEMS)
    sys = SYSTEMS(isys);
    Ms = M(string(M.System)==sys,:);
    Ss = S(string(S.System)==sys,:);

    for im=1:numel(TARGET_MONTHS)
        targetMonth = TARGET_MONTHS(im);

        % Construct the same complete-case annual sample for all four models.
        OBS = struct('Year',{},'Qpre',{},'Cpre',{},'AprilFWV',{}, ...
                     'FWV',{},'DeltaFWV',{},'WindU',{},'WindV',{});

        for yr=2010:2023
            it = find(Ms.Year==yr & Ms.Month==targetMonth,1);
            ia = find(Ms.Year==yr & Ms.Month==4,1);
            ip = zeros(targetMonth-5,1);
            for mm=5:targetMonth-1
                idxPrior = find(Ms.Year==yr & Ms.Month==mm,1);
                if isempty(idxPrior)
                    ip(mm-4)=0;
                else
                    ip(mm-4)=idxPrior;
                end
            end
            if isempty(it) || isempty(ia) || any(ip==0), continue; end

            prior = Ms(ip,:);
            qPrior = double(prior.MonthlyRiverQ_km3);
            if any(~isfinite(qPrior)) || any(qPrior<0) || sum(qPrior)<=0
                continue;
            end

            qPre = sum(qPrior);
            monthIndex = (1:numel(qPrior))';
            cPre = sum(monthIndex.*qPrior)/qPre;

            % For September, prior months are the complete May-August
            % hydrograph. Confirm that this reproduces the audited annual
            % timing centroid used in the existing Figure 6 analysis.
            if targetMonth==9
                annualRow = find(A.System==sys & A.Year==yr,1);
                assert(~isempty(annualRow) && ...
                    abs(cPre-double(A.TimingCentroid_MonthIndex(annualRow)))<1e-8, ...
                    'September prior centroid does not match audited annual centroid (%s, %d).', ...
                    sys,yr);
            end

            srow = find(Ss.Year==yr,1);
            if isempty(srow)
                windU=NaN; windV=NaN;
            else
                windU=double(Ss.WindU_mps(srow));
                windV=double(Ss.WindV_mps(srow));
            end

            r = struct();
            r.Year = yr;
            r.Qpre = qPre;
            r.Cpre = cPre;
            r.AprilFWV = double(Ms.FWV_km3(ia));
            r.FWV = double(Ms.FWV_km3(it));
            r.DeltaFWV = double(Ms.DeltaFWV_fromApril_km3(it));
            r.WindU = windU;
            r.WindV = windV;

            vals = [r.Qpre r.Cpre r.AprilFWV r.FWV r.DeltaFWV];
            if all(isfinite(vals))
                OBS(end+1)=r; %#ok<SAGROW>
            end
        end

        assert(numel(OBS)>=12, ...
            'Fewer than 12 complete years for %s, target month %d.',sys,targetMonth);

        years = [OBS.Year]';
        qPre = [OBS.Qpre]';
        cPre = [OBS.Cpre]';
        april = [OBS.AprilFWV]';
        yFWV = [OBS.FWV]';
        yDelta = [OBS.DeltaFWV]';

        X = cell(1,4);
        X{1} = [qPre years];
        X{2} = [qPre years april];
        X{3} = [qPre years cPre];
        X{4} = [qPre years april cPre];

        modelNames = ["Base_Qpre_Year","Add_AprilFWV", ...
                      "Add_PriorTiming","Add_AprilFWV_and_Timing"];

        for responseIndex=1:2
            if responseIndex==1
                y = yFWV;
                responseName = "AbsoluteFWV";
            else
                y = yDelta;
                responseName = "DeltaFWV_fromApril";
            end

            scores = repmat(struct('R2',NaN,'RMSE',NaN,'MAE',NaN,'Pred',[]),1,4);
            for imodel=1:4
                scores(imodel)=loyoRidge(X{imodel},y,LAMBDA_PRIMARY);
            end

            dState = scores(2).R2-scores(1).R2;
            dTiming = scores(3).R2-scores(1).R2;
            dTimingGivenState = scores(4).R2-scores(2).R2;
            dStateGivenTiming = scores(4).R2-scores(3).R2;
            dJoint = scores(4).R2-scores(1).R2;
            rmseImprove = 100*(scores(2).RMSE-scores(4).RMSE)/scores(2).RMSE;

            PRIMARY_ROWS(end+1,:) = {sys,targetMonth,responseName,numel(y), ...
                scores(1).R2,scores(2).R2,scores(3).R2,scores(4).R2, ...
                dState,dTiming,dTimingGivenState,dStateGivenTiming,dJoint, ...
                scores(2).RMSE,scores(4).RMSE,rmseImprove,LAMBDA_PRIMARY}; %#ok<SAGROW>

            % Save year-specific LOYO predictions from the state-only and
            % joint models, so the incremental timing contribution is auditable.
            for k=1:numel(y)
                PRED_ROWS(end+1,:) = {sys,targetMonth,responseName,years(k), ...
                    y(k),scores(2).Pred(k),scores(4).Pred(k), ...
                    abs(y(k)-scores(2).Pred(k)),abs(y(k)-scores(4).Pred(k)), ...
                    (y(k)-scores(2).Pred(k))^2-(y(k)-scores(4).Pred(k))^2, ...
                    scores(2).RMSE,scores(4).RMSE}; %#ok<SAGROW>
            end

            % Lambda sensitivity.
            for il=1:numel(LAMBDA_GRID)
                lam=LAMBDA_GRID(il);
                sc=repmat(struct('R2',NaN,'RMSE',NaN,'MAE',NaN,'Pred',[]),1,4);
                for imodel=1:4
                    sc(imodel)=loyoRidge(X{imodel},y,lam);
                end
                LAMBDA_ROWS(end+1,:) = {sys,targetMonth,responseName,lam, ...
                    sc(2).R2-sc(1).R2,sc(3).R2-sc(1).R2, ...
                    sc(4).R2-sc(2).R2,sc(4).R2-sc(3).R2, ...
                    100*(sc(2).RMSE-sc(4).RMSE)/sc(2).RMSE}; %#ok<SAGROW>
            end

            % Delete-one-year sensitivity: omit one year, then rerun LOYO-CV
            % for state-only and joint models on the remaining years.
            for k=1:numel(y)
                keep=true(numel(y),1); keep(k)=false;
                scState=loyoRidge(X{2}(keep,:),y(keep),LAMBDA_PRIMARY);
                scJoint=loyoRidge(X{4}(keep,:),y(keep),LAMBDA_PRIMARY);
                DELETE_ROWS(end+1,:) = {sys,targetMonth,responseName,years(k), ...
                    numel(y)-1,scState.R2,scJoint.R2, ...
                    scJoint.R2-scState.R2, ...
                    100*(scState.RMSE-scJoint.RMSE)/scState.RMSE}; %#ok<SAGROW>
            end
        end

        % September-only wind-adjusted model. May-August ERA5 winds precede
        % the September target; the same seasonal wind average is NOT used
        % for July/August targets to avoid future information leakage.
        if targetMonth==9 && all(isfinite([OBS.WindU])) && all(isfinite([OBS.WindV]))
            Xw = cell(1,4);
            Xw{1} = [qPre years [OBS.WindU]' [OBS.WindV]'];
            Xw{2} = [qPre years [OBS.WindU]' [OBS.WindV]' april];
            Xw{3} = [qPre years [OBS.WindU]' [OBS.WindV]' cPre];
            Xw{4} = [qPre years [OBS.WindU]' [OBS.WindV]' april cPre];

            for responseIndex=1:2
                if responseIndex==1
                    y=yFWV; responseName="AbsoluteFWV";
                else
                    y=yDelta; responseName="DeltaFWV_fromApril";
                end
                sc=repmat(struct('R2',NaN,'RMSE',NaN,'MAE',NaN,'Pred',[]),1,4);
                for imodel=1:4
                    sc(imodel)=loyoRidge(Xw{imodel},y,LAMBDA_PRIMARY);
                end
                SEPT_WIND_ROWS(end+1,:)={sys,responseName,numel(y), ...
                    sc(1).R2,sc(2).R2,sc(3).R2,sc(4).R2, ...
                    sc(4).R2-sc(2).R2,sc(2).RMSE,sc(4).RMSE, ...
                    100*(sc(2).RMSE-sc(4).RMSE)/sc(2).RMSE,LAMBDA_PRIMARY}; %#ok<SAGROW>

                % Wind-adjusted lambda and delete-one-year sensitivities.
                for il=1:numel(LAMBDA_GRID)
                    lam=LAMBDA_GRID(il);
                    a=loyoRidge(Xw{2},y,lam);
                    b=loyoRidge(Xw{4},y,lam);
                    LAMBDA_ROWS(end+1,:)={sys,9,responseName+"_WindAdjusted",lam, ...
                        NaN,NaN,b.R2-a.R2,NaN, ...
                        100*(a.RMSE-b.RMSE)/a.RMSE}; %#ok<SAGROW>
                end
                for k=1:numel(y)
                    keep=true(numel(y),1);keep(k)=false;
                    a=loyoRidge(Xw{2}(keep,:),y(keep),LAMBDA_PRIMARY);
                    b=loyoRidge(Xw{4}(keep,:),y(keep),LAMBDA_PRIMARY);
                    DELETE_ROWS(end+1,:)={sys,9,responseName+"_WindAdjusted",years(k), ...
                        numel(y)-1,a.R2,b.R2,b.R2-a.R2, ...
                        100*(a.RMSE-b.RMSE)/a.RMSE}; %#ok<SAGROW>
                end
            end
        end
    end
end

Primary = cell2table(PRIMARY_ROWS,'VariableNames', ...
 {'System','TargetMonth','Response','N','CV_R2_Base','CV_R2_State', ...
  'CV_R2_Timing','CV_R2_Joint','DeltaR2_State','DeltaR2_TimingMarginal', ...
  'DeltaR2_TimingGivenState','DeltaR2_StateGivenTiming','DeltaR2_Joint', ...
  'RMSE_State','RMSE_Joint','RMSE_Improvement_Timing_pct','Lambda'});

Lambda = cell2table(LAMBDA_ROWS,'VariableNames', ...
 {'System','TargetMonth','Response','Lambda','DeltaR2_StateMarginal', ...
  'DeltaR2_TimingMarginal','DeltaR2_TimingGivenState', ...
  'DeltaR2_StateGivenTiming','RMSE_Improvement_Timing_pct'});

DeleteOne = cell2table(DELETE_ROWS,'VariableNames', ...
 {'System','TargetMonth','Response','OmittedYear','N_Remaining', ...
  'CV_R2_State','CV_R2_Joint','DeltaR2_TimingGivenState', ...
  'RMSE_Improvement_Timing_pct'});

Predictions = cell2table(PRED_ROWS,'VariableNames', ...
 {'System','TargetMonth','Response','Year','Observed', ...
  'Pred_StateOnly','Pred_StatePlusTiming','AbsError_StateOnly', ...
  'AbsError_StatePlusTiming','SquaredError_Improvement', ...
  'RMSE_StateOnly','RMSE_StatePlusTiming'});

SeptemberWind = cell2table(SEPT_WIND_ROWS,'VariableNames', ...
 {'System','Response','N','CV_R2_Base_QYearWind','CV_R2_State', ...
  'CV_R2_Timing','CV_R2_Joint','DeltaR2_TimingGivenState', ...
  'RMSE_State','RMSE_Joint','RMSE_Improvement_Timing_pct','Lambda'});

writetable(Primary,fullfile(OUT,'Monthly_LOYO_Primary.csv'));
writetable(Lambda,fullfile(OUT,'Monthly_LOYO_LambdaSensitivity.csv'));
writetable(DeleteOne,fullfile(OUT,'Monthly_LOYO_DeleteOneYear.csv'));
writetable(Predictions,fullfile(OUT,'Monthly_LOYO_Predictions.csv'));
writetable(SeptemberWind,fullfile(OUT,'September_WindAdjusted_LOYO.csv'));

%% 3. Compare the monthly FWV result with the existing September SSS models
% Existing Figure 6 model indices:
% 1 = Q + wind
% 2 = Q + wind + hydrograph centroid
% 6 = Q + wind + April FWV
% 7 = Q + wind + April FWV + hydrograph centroid
SSS_ROWS=cell(0,10);
for isys=1:numel(SYSTEMS)
    sys=SYSTEMS(isys);
    rows=SM(string(SM.System)==sys,:);
    m1=rows(rows.ModelIndex==1,:);
    m2=rows(rows.ModelIndex==2,:);
    m6=rows(rows.ModelIndex==6,:);
    m7=rows(rows.ModelIndex==7,:);
    assert(height(m1)==1&&height(m2)==1&&height(m6)==1&&height(m7)==1, ...
        'Missing Figure 6 model score for %s.',sys);

    SSS_ROWS(end+1,:)={sys,m1.N,m1.CV_R2,m2.CV_R2,m6.CV_R2,m7.CV_R2, ...
        m2.CV_R2-m1.CV_R2,m7.CV_R2-m6.CV_R2, ...
        m6.CV_R2-m1.CV_R2,m7.CV_R2-m2.CV_R2}; %#ok<SAGROW>
end
SSSComparison=cell2table(SSS_ROWS,'VariableNames', ...
 {'System','N','CV_R2_QWind','CV_R2_QWindTiming','CV_R2_QWindApril', ...
  'CV_R2_QWindAprilTiming','DeltaR2_TimingMarginal', ...
  'DeltaR2_TimingGivenAprilFWV','DeltaR2_AprilMarginal', ...
  'DeltaR2_AprilGivenTiming'});
writetable(SSSComparison,fullfile(OUT,'Existing_Figure6_SSS_ModelComparison.csv'));

%% 4. Revisit the Q-matched year pairs: add antecedent state and hydrograph TVD
% Existing matched pairs were selected using seasonal May-August Q volume.
% Add pairwise differences in April FWV, hydrograph centroid, seasonal FWV
% adjustment, September FWV and September SSS.
PAIR_ROWS=cell(0,14);
for ip=1:height(P)
    sys=string(P.System(ip));
    ya=double(P.YearA(ip));yb=double(P.YearB(ip));
    a=A(string(A.System)==sys & A.Year==ya,:);
    b=A(string(A.System)==sys & A.Year==yb,:);
    if height(a)~=1 || height(b)~=1, continue; end

    qa=nan(1,4);qb=nan(1,4);
    for j=1:4
        ma=M(string(M.System)==sys & M.Year==ya & M.Month==(j+4),:);
        mb=M(string(M.System)==sys & M.Year==yb & M.Month==(j+4),:);
        if height(ma)~=1 || height(mb)~=1, continue; end
        qa(j)=double(ma.MonthlyRiverQ_km3);
        qb(j)=double(mb.MonthlyRiverQ_km3);
    end
    if any(~isfinite([qa qb])) || sum(qa)<=0 || sum(qb)<=0, continue; end

    fa=qa/sum(qa);fb=qb/sum(qb);
    tvd=0.5*sum(abs(fa-fb));
    dApril=double(b.AprilFWV_km3-a.AprilFWV_km3);
    meanApril=mean([double(a.AprilFWV_km3),double(b.AprilFWV_km3)]);
    dAprilPct=100*dApril/meanApril;

    PAIR_ROWS(end+1,:)={sys,ya,yb,100*double(P.RelQDiff(ip)),tvd, ...
        double(b.TimingCentroid_MonthIndex-a.TimingCentroid_MonthIndex), ...
        dApril,dAprilPct, ...
        double(b.SeasonalDeltaFWV_km3-a.SeasonalDeltaFWV_km3), ...
        double(b.SeptemberFWV_km3-a.SeptemberFWV_km3), ...
        double(P.SSSDiff_PSU(ip)),double(P.AbsSSSDiff_PSU(ip)), ...
        abs(dAprilPct)<=APRIL_SIMILAR_PCT && tvd>=TVD_DIFFERENT, ...
        abs(dAprilPct)>=APRIL_DIFFERENT_PCT && tvd<=TVD_SIMILAR}; %#ok<SAGROW>
end

Pairwise = cell2table(PAIR_ROWS,'VariableNames', ...
 {'System','YearA','YearB','QDifference_pct','Hydrograph_TVD', ...
  'Delta_TimingCentroid_month','Delta_AprilFWV_km3', ...
  'RelativeDelta_AprilFWV_pct','Delta_SeasonalFWV_km3', ...
  'Delta_SeptemberFWV_km3','Delta_SeptemberSSS_PSU', ...
  'AbsDelta_SeptemberSSS_PSU','TimingContrast_SameQSameApril', ...
  'StateContrast_SameQSimilarShape'});

TimingContrastPairs = Pairwise(Pairwise.TimingContrast_SameQSameApril,:);
StateContrastPairs = Pairwise(Pairwise.StateContrast_SameQSimilarShape,:);

writetable(Pairwise,fullfile(OUT,'QMatchedPairs_IntegratedContrasts.csv'));
writetable(TimingContrastPairs,fullfile(OUT,'QMatchedPairs_TimingContrastCandidates.csv'));
writetable(StateContrastPairs,fullfile(OUT,'QMatchedPairs_AntecedentStateContrastCandidates.csv'));

%% 5. Compact system-level synthesis table
SYNTH=cell(0,10);
for isys=1:numel(SYSTEMS)
    sys=SYSTEMS(isys);
    p9=Primary(string(Primary.System)==sys & Primary.TargetMonth==9 & ...
        Primary.Response=="AbsoluteFWV",:);
    d9=Primary(string(Primary.System)==sys & Primary.TargetMonth==9 & ...
        Primary.Response=="DeltaFWV_fromApril",:);
    s=SSSComparison(SSSComparison.System==sys,:);

    w=SeptemberWind(SeptemberWind.System==sys & ...
        SeptemberWind.Response=="AbsoluteFWV",:);
    if height(p9)==1 && height(d9)==1 && height(s)==1
        if height(w)==1, windTiming=w.DeltaR2_TimingGivenState; else, windTiming=NaN; end
        SYNTH(end+1,:)={sys,p9.N,p9.DeltaR2_TimingGivenState, ...
            d9.DeltaR2_TimingGivenState,windTiming, ...
            s.DeltaR2_TimingMarginal,s.DeltaR2_TimingGivenAprilFWV, ...
            p9.RMSE_Improvement_Timing_pct,d9.RMSE_Improvement_Timing_pct, ...
            height(Pairwise(Pairwise.System==sys,:))}; %#ok<SAGROW>
    end
end
Synthesis=cell2table(SYNTH,'VariableNames', ...
 {'System','N_Monthly','FWV_September_TimingGivenApril', ...
  'DeltaFWV_September_TimingGivenApril', ...
  'FWV_September_TimingGivenAprilAndWind', ...
  'SSS_September_TimingMarginal','SSS_September_TimingGivenApril', ...
  'FWV_RMSE_Improvement_pct','DeltaFWV_RMSE_Improvement_pct', ...
  'N_QMatchedPairs'});
writetable(Synthesis,fullfile(OUT,'Integrated_SystemSynthesis.csv'));

%% 6. Diagnostic figure: conditional timing information by system and month
% Main panel: absolute FWV. Supplementary panel: change from April.
fig=figure('Color','w','Renderer','painters', ...
    'Units','centimeters','Position',[2 2 19 10]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for responseIndex=1:2
    if responseIndex==1, resp="AbsoluteFWV"; else, resp="DeltaFWV_fromApril"; end
    D=Primary(Primary.Response==resp,:);
    mat=nan(numel(SYSTEMS),numel(TARGET_MONTHS));
    for i=1:numel(SYSTEMS)
        for j=1:numel(TARGET_MONTHS)
            rr=D(D.System==SYSTEMS(i)&D.TargetMonth==TARGET_MONTHS(j),:);
            if height(rr)==1, mat(i,j)=rr.DeltaR2_TimingGivenState; end
        end
    end
    nexttile;
    imagesc(mat);
    set(gca,'YDir','normal','XTick',1:3,'XTickLabel',{'July','August','September'}, ...
        'YTick',1:4,'YTickLabel',{'Mackenzie','Kolyma','Lena','Kara'}, ...
        'FontSize',9,'TickLength',[0 0]);
    xlabel('Target month');
    if responseIndex==1
        title('Timing gain beyond April FWV: absolute shelf FWV');
    else
        title('Timing gain beyond April FWV: FWV change from April');
    end
    c=colorbar; c.Label.String='\Delta LOYO-CV R^2';
    caxis([-0.5 0.5]);
    for i=1:4
        for j=1:3
            if isfinite(mat(i,j))
                text(j,i,sprintf('%+.2f',mat(i,j)), ...
                    'HorizontalAlignment','center','FontSize',9,'Color','k');
            end
        end
    end
end
exportgraphics(fig,fullfile(OUT,'IntegratedTimingState_Heatmap.png'),'Resolution',300);
exportgraphics(fig,fullfile(OUT,'IntegratedTimingState_Heatmap.pdf'),'ContentType','vector');

%% 7. Audit notes
fid=fopen(fullfile(OUT,'IntegratedTimingState_README.txt'),'w');
assert(fid>0,'Cannot write analysis README.');
fprintf(fid,'Integrated hydrograph timing + antecedent shelf-state analysis.\n\n');
fprintf(fid,'Monthly target months: July, August, September.\n');
fprintf(fid,'Prior Q and prior timing centroid use May through month-before-target only.\n');
fprintf(fid,'Primary outcome: absolute monthly shelf FWV.\n');
fprintf(fid,'Secondary outcome: FWV change from April. Because April FWV is included as a predictor and is subtracted in this response, interpret this secondary model cautiously due to mathematical coupling/regression-to-the-mean.\n');
fprintf(fid,'Models: Base=Qpre+Year; State=Base+AprilFWV; Timing=Base+prior centroid; Joint=Base+AprilFWV+prior centroid.\n');
fprintf(fid,'LOYO-CV uses training-fold predictor standardization and fixed ridge lambda %.2f.\n',LAMBDA_PRIMARY);
fprintf(fid,'Lambda sensitivity: %s.\n',mat2str(LAMBDA_GRID));
fprintf(fid,'September wind sensitivity uses May-August ERA5 wind components only for September targets. It is not used for July/August targets to avoid future leakage.\n');
fprintf(fid,'Pairwise matched contrasts use existing Q-matched pairs. Pairs share years and are not independent; use descriptively only.\n');
fprintf(fid,'Illustrative pair thresholds: April similar <= %.1f%% and TVD >= %.2f; April different >= %.1f%% and TVD <= %.2f.\n', ...
    APRIL_SIMILAR_PCT,TVD_DIFFERENT,APRIL_DIFFERENT_PCT,TVD_SIMILAR);
fprintf(fid,'Delta CV-R2 is a difference in cross-validated predictive skill, not a p-value or causal effect.\n');
fprintf(fid,'The September SSS comparison reads existing Figure 6 model scores: Model 1=Q+wind, 2=Q+wind+centroid, 6=Q+wind+April FWV, 7=Q+wind+April FWV+centroid.\n');
fclose(fid);

fprintf('\n=== Monthly integrated synthesis ===\n');
disp(Synthesis);
fprintf('\n=== Q-matched timing contrast candidates ===\n');
disp(TimingContrastPairs);
fprintf('\n=== Q-matched antecedent-state contrast candidates ===\n');
disp(StateContrastPairs);
fprintf('\nOutputs saved to:\n%s\n',OUT);

%% LOCAL FUNCTIONS
function needVars(T,vars)
    missing=setdiff(vars,T.Properties.VariableNames);
    assert(isempty(missing),'Missing required table variables: %s',strjoin(missing,', '));
end

function out=loyoRidge(X,y,lambda)
    X=double(X);y=double(y(:));
    n=numel(y);pred=nan(n,1);
    for k=1:n
        train=true(n,1);train(k)=false;
        Xtr=X(train,:);ytr=y(train);xt=X(k,:);
        mu=mean(Xtr,1);sd=std(Xtr,0,1);sd(sd<1e-12)=1;
        Z=(Xtr-mu)./sd;zt=(xt-mu)./sd;
        ybar=mean(ytr);
        beta=(Z'*Z+lambda*eye(size(Z,2)))\(Z'*(ytr-ybar));
        pred(k)=ybar+zt*beta;
    end
    denom=sum((y-mean(y)).^2);
    out=struct();
    out.R2=1-sum((y-pred).^2)/denom;
    out.RMSE=sqrt(mean((y-pred).^2));
    out.MAE=mean(abs(y-pred));
    out.Pred=pred;
end
