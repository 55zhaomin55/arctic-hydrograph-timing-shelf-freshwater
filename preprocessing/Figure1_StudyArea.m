
%% FIGURE 1 | Study area | Original basin boundary MAT + IHO marine boundaries
% Standalone. Geographic labels only; excludes Yukon from investigated systems.
% Map style retained from supplied map(2).m; M_Map + Mapping Toolbox
clear;clc;close all;
CFG=openresearch_config();
basinRoot=CFG.basinRoot;
seaShp=CFG.seaShapefile;
riverShp=CFG.riverShapefile;
out=fullfile(CFG.outputRoot,'Figure1');
if ~isfolder(out),mkdir(out);end
assert(exist('m_proj','file')==2,'M_Map not installed/on path');
assert(isfile(seaShp),'Missing IHO sea boundary shapefile');

% Kept original basin indices:
% Mackenzie=1, Kolyma=3, Lena=4, Yenisei=5, Ob=6
keys={'maken','kolyma','lena','yenisei','ob'};
names={'Mackenzie','Kolyma','Lena','Yenisei','Ob'};
colors=[186 205 225;215 194 221;203 229 190; ...
        231 223 155;230 196 176]/255;

B=cell(1,numel(keys));
for k=1:numel(keys)
    f=fullfile(basinRoot,keys{k},[keys{k} '.mat']);
    assert(isfile(f),'Missing basin MAT: %s',f);
    v=load(f,keys{k});
    B{k}=v.(keys{k});
    assert(isnumeric(B{k})&&size(B{k},1)==2, ...
        'Invalid basin XY: %s',keys{k});
end

C.ocean=[236 245 250]/255;
C.land=[246 245 241]/255;
C.coast=[126 139 148]/255;
C.shelf=[103 154 188]/255;
C.seaBorder=[150 130 100]/255;
C.river=[104 147 178]/255;
C.edge=[61 70 79]/255;
C.seaText=[15 35 55]/255;

fig=figure('Color','w','Units','centimeters', ...
    'Position',[2 2 20.0 19.0],'Renderer','painters');
ax=axes(fig,'Position',[.025 .025 .95 .95]);
axes(ax);hold on;

m_proj('stereographic','lat',90,'long',0,'radius',50);
m_grid('box','on','xtick',[],'ytick',[], ...
    'backgroundcolor',C.ocean, ...
    'color',[.78 .82 .85],'linewidth',.5);

% 200-m isobath
try
    m_etopo2('contour',[-200 -200], ...
        'color',C.shelf,'linewidth',.9);
catch ME
    warning('200-m isobath unavailable: %s',ME.message);
end

m_coast('patch',C.land, ...
    'edgecolor',C.coast,'linewidth',.52);

% Five basin polygons belonging to four river-shelf systems
for k=1:numel(keys)
    xy=B{k};
    m_patch(xy(1,:),xy(2,:),colors(k,:), ...
        'edgecolor',C.edge,'linewidth',.85);
end

% Restrict selected Natural Earth river lines to retained catchments.
% This avoids drawing the original Yukon river line.
if isfile(riverShp)
    try
        RR=shaperead(riverShp);

        % Indices retained from the original map source.
        ids=[1462 1463 1450 669 758 661 662 663 722];
        ids=ids(ids<=numel(RR));

        for j=ids
            x=RR(j).X;
            y=RR(j).Y;

            keep=false(size(x));

            for k=1:numel(B)
                poly=B{k};

                keep=keep | inpolygon( ...
                    x,y,poly(1,:),poly(2,:));
            end

            x(~keep)=NaN;
            y(~keep)=NaN;

            if any(isfinite(x))
                m_line(x,y, ...
                    'color',C.river,'linewidth',.65);
            end
        end

    catch ME
        warning('River layer skipped: %s',ME.message);
    end
end

% Actual IHO marginal-sea boundaries as geographic context
S=shaperead(seaShp);

for j=1:numel(S)
    if isfield(S,'X') && ~isempty(S(j).X)
        m_line(S(j).X,S(j).Y, ...
            'color',C.seaBorder,'linewidth',1.1);
    end
end

% Gauging stations, not exact coastal river-mouth coordinates
stationLon=[-133.74 158.72 127.39 86.48 66.60];
stationLat=[67.45 68.73 70.68 67.43 66.63];

m_plot(stationLon,stationLat,'^', ...
    'linestyle','none', ...
    'markersize',6.4, ...
    'markerfacecolor',[193 64 56]/255, ...
    'markeredgecolor','w','linewidth',.75);

% Basin labels
labelLon=[-129 157.5 123 91 78];
labelLat=[65.4 68.2 67.5 63.8 59.7];

for k=1:numel(keys)
    m_text(labelLon(k),labelLat(k),names{k}, ...
        'fontname','Arial','fontsize',10.3, ...
        'fontweight','bold', ...
        'color',[.11 .13 .15], ...
        'horizontalalignment','center', ...
        'verticalalignment','middle', ...
        'interpreter','none');
end

% Only label the four studied marginal seas
seaNames={'Beaufort Sea','East Siberian Sea', ...
          'Laptev Sea','Kara Sea'};
seaLon=[-140 164 126 77];
seaLat=[76.8 77.5 79 79];

for k=1:4
    m_text(seaLon(k),seaLat(k),seaNames{k}, ...
        'fontname','Arial','fontsize',10, 'fontweight','bold',...
        'fontangle','italic','color',C.seaText, ...
        'horizontalalignment','center', ...
        'verticalalignment','middle', ...
        'interpreter','none');
end

m_text(0,90,'Arctic Ocean', ...
    'fontname','Arial','fontsize',13, ...
    'fontangle','italic','color',[.33 .47 .57], ...
    'horizontalalignment','center', ...
    'verticalalignment','middle');

drawnow;

exportgraphics(fig,fullfile(out,'Figure1_StudyArea.png'), ...
    'Resolution',600);


exportgraphics(fig,fullfile(out,'Figure1_StudyArea.pdf'), ...
    'ContentType','vector','BackgroundColor','white');
savefig(fig,fullfile(out,'Figure1_StudyArea.fig'));
fprintf('Figure1 study area complete: %s\n',out);
