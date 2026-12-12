%% Figure 1 | Arctic river basins and receiving shelf seas
% New style:
% - keep polar projection
% - keep the same scientific information
% - change visual language from "solid basin-fill map"
%   to "boundary-dominant scientific map"
% - output PNG/PDF/FIG to:

clear; clc; close all;

%% =========================
% Paths
% ==========================
cfg = openresearch_config();
basinRoot = cfg.basinRoot;
seaShp    = cfg.seaShapefile;
riverShp  = cfg.riverShapefile;
outDir    = cfg.processedOutputRoot;

if ~isfolder(outDir)
    mkdir(outDir);
end

assert(exist('m_proj','file')==2,'M_Map is required.');
assert(isfile(seaShp),'Missing sea shapefile: %s',seaShp);

%% =========================
% Basin data
% ==========================
keys  = {'maken','kolyma','lena','yenisei','ob'};
names = {'Mackenzie','Kolyma','Lena','Yenisei','Ob'};

B = cell(1,numel(keys));
for k = 1:numel(keys)
    f = fullfile(basinRoot,keys{k},[keys{k} '.mat']);
    assert(isfile(f),'Missing basin MAT file: %s',f);
    s = load(f,keys{k});
    B{k} = s.(keys{k});
    assert(isnumeric(B{k}) && size(B{k},1)==2, ...
        'Invalid basin coordinate array in %s',f);
end

%% =========================
% Colours | NEW STYLE
% ==========================
C.ocean      = [240 246 250]/255;
C.land       = [248 247 242]/255;
C.coast      = [120 128 135]/255;
C.grid       = [198 208 215]/255;
C.seaBorder  = [178 168 150]/255;
C.isobath    = [84 123 160]/255;
C.riverMinor = [180 205 228]/255;
C.riverMain  = [59 114 172]/255;
C.text       = [35 47 58]/255;
C.seaText    = [33 72 104]/255;
C.station    = [196 67 58]/255;
C.mouth      = [42 78 110]/255;

% Basin boundary colours only (dominant change)
C.basin = [ ...
     89 123 157;   % Mackenzie
    180 116  50;   % Kolyma
    132  72  49;   % Lena
    124 118  55;   % Yenisei
     97  70  40] / 255;

% extremely light optional fills (visually very different from original)
C.basinFill = [ ...
    232 238 244;
    244 236 228;
    240 231 226;
    240 238 224;
    236 230 222] / 255;

%% =========================
% Figure
% ==========================
fig = figure('Color','w','Units','centimeters', ...
    'Position',[2 2 19.2 18.8], 'Renderer','painters');

ax = axes(fig,'Position',[0.03 0.08 0.94 0.88]);
axes(ax); hold(ax,'on');

m_proj('stereographic','lat',90,'long',0,'radius',50);

m_grid('box','on','xtick',[],'ytick',[], ...
    'backgroundcolor',C.ocean, ...
    'color',C.grid, 'linewidth',0.45, ...
    'linestyle',':');

%% Polar latitude guides
for lat0 = [60 70 80]
    phi = linspace(-180,180,721);
    m_line(phi,lat0+0*phi,'color',C.grid,'linewidth',0.35,'linestyle',':');
end

%% 200-m isobath
try
    m_etopo2('contour',[-200 -200], ...
        'color',C.isobath, 'linewidth',1.05);
catch ME
    warning('Could not draw 200-m isobath: %s',ME.message);
end

%% Coast
m_coast('patch',C.land,'edgecolor',C.coast,'linewidth',0.55);

%% Basins: very light fill + stronger coloured boundary
for k = 1:numel(B)
    xy = B{k};
    hp = m_patch(xy(1,:),xy(2,:),C.basinFill(k,:), ...
        'edgecolor',C.basin(k,:), ...
        'linewidth',1.25);
    if isprop(hp,'FaceAlpha')
        set(hp,'FaceAlpha',0.16);
    end
end

%% IHO marginal-sea boundaries
S = shaperead(seaShp);
for j = 1:numel(S)
    if isfield(S,'X') && ~isempty(S(j).X)
        m_line(S(j).X,S(j).Y, ...
            'color',C.seaBorder,'linewidth',0.55);
    end
end

%% River network
% draw all available important rivers lightly, then highlight main stems
if isfile(riverShp)
    try
        RR = shaperead(riverShp);

        % first pass: all river lines clipped by any study basin
        for j = 1:numel(RR)
            x = RR(j).X; y = RR(j).Y;
            if isempty(x), continue; end

            keep = false(size(x));
            for k = 1:numel(B)
                poly = B{k};
                keep = keep | inpolygon(x,y,poly(1,:),poly(2,:));
            end

            x(~keep) = NaN;
            y(~keep) = NaN;

            if any(isfinite(x))
                m_line(x,y,'color',C.riverMinor,'linewidth',0.35);
            end
        end

        % second pass: highlight selected main-stem IDs
        mainIDs = [1462 1463 1450 669 758 661 662 663 722];
        mainIDs = mainIDs(mainIDs<=numel(RR));

        for j = mainIDs
            x = RR(j).X; y = RR(j).Y;
            keep = false(size(x));
            for k = 1:numel(B)
                poly = B{k};
                keep = keep | inpolygon(x,y,poly(1,:),poly(2,:));
            end
            x(~keep) = NaN;
            y(~keep) = NaN;
            if any(isfinite(x))
                m_line(x,y,'color',C.riverMain,'linewidth',1.00);
            end
        end
    catch ME
        warning('River network skipped: %s',ME.message);
    end
end

%% River-mouth centres
mouthLon = [-136.5 160 130 80 70];
mouthLat = [69.5   70  72  73 73];

m_plot(mouthLon,mouthLat,'o', ...
    'linestyle','none', ...
    'markersize',7.2, ...
    'markerfacecolor','w', ...
    'markeredgecolor',C.mouth, ...
    'linewidth',1.2);

%% Discharge gauging stations
stationLon = [-133.74 158.72 127.39 86.48 66.60];
stationLat = [67.45   68.73  70.68 67.43 66.63];

m_plot(stationLon,stationLat,'^', ...
    'linestyle','none', ...
    'markersize',7.2, ...
    'markerfacecolor',C.station, ...
    'markeredgecolor','w', ...
    'linewidth',0.9);

%% Labels
% Basin labels
labelLon = [-128.5 153.0 121.5 89.5 77.8];
labelLat = [  66.0  70.5  67.8 64.5 60.3];
for k = 1:numel(names)
    m_text(labelLon(k),labelLat(k),names{k}, ...
        'FontName','Arial','FontSize',10.2,'FontWeight','bold', ...
        'Color',C.text, ...
        'HorizontalAlignment','center', ...
        'BackgroundColor','w', ...
        'Margin',1.0);
end

% Sea labels
seaNames = {'Beaufort Sea','East Siberian Sea','Laptev Sea','Kara Sea'};
seaLon   = [-141 162 123 77];
seaLat   = [  76  77  78 78];
for k = 1:numel(seaNames)
    m_text(seaLon(k),seaLat(k),seaNames{k}, ...
        'FontName','Arial','FontSize',9.2, ...
        'FontWeight','bold','FontAngle','italic', ...
        'Color',C.seaText, ...
        'HorizontalAlignment','center');
end

m_text(0,89.3,'Arctic Ocean', ...
    'FontName','Arial','FontSize',13, ...
    'FontAngle','italic', ...
    'Color',[0.29 0.45 0.58], ...
    'HorizontalAlignment','center');

% latitude tags
m_text(0,60.5,'60°N','FontName','Arial','FontSize',7.2,'Color',C.coast,'HorizontalAlignment','center');
m_text(0,70.5,'70°N','FontName','Arial','FontSize',7.2,'Color',C.coast,'HorizontalAlignment','center');
m_text(0,80.5,'80°N','FontName','Arial','FontSize',7.2,'Color',C.coast,'HorizontalAlignment','center');


%% Export
drawnow;
exportgraphics(fig,fullfile(outDir,'Figure1_StudyArea.png'), ...
    'Resolution',600,'BackgroundColor','white');

figureDataDir = fullfile(cfg.processedOutputRoot,'Figure1');
if ~isfolder(figureDataDir), mkdir(figureDataDir); end
savefig(fig,fullfile(figureDataDir,'Figure1.fig'));
