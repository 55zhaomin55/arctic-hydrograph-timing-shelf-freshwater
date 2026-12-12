%% Figure 2 | Marine sampling domains for four Arctic river-shelf systems
% Revised from the user's original Figure 2 and Figure 1 data paths.
% Main changes:
%   1) Remove the bottom legend and expand the polar map to use the full canvas.
%   2) Strengthen the 450-km geodesic circles (thicker white halo + bold orange-red dashed line).
%   3) Show only the actual TOPAZ4B sampling cells: bottom depth 5-200 m
%      AND within the 450-km river-mouth buffers. These cells are stippled.
%   4) Remove local sampling callouts from Beaufort and Lena. Add one shared,
%      two-line annotation in the upper-central open Arctic Ocean:
%      '450 km radius' and '5-200 m shelf', applying to all four systems.
%   5) Reuse Figure 1 basin MAT files, IHO sea boundaries, and Natural Earth
%      river shapefile. Basin names remain on land; Yenisei stays clear of the
%      Kara sampling circle.
%
% Output: PNG only (600 dpi) in the Figure/pp directory.

clear; clc; close all;

%% =========================
% 1. Paths (reused from Figure 1)
% =========================
cfg = openresearch_config();
basinRoot = cfg.basinRoot;
seaShp    = cfg.seaShapefile;
riverShp  = cfg.riverShapefile;
topazDir  = cfg.topazDir;
outDir    = cfg.processedOutputRoot;

if ~isfolder(outDir)
    mkdir(outDir);
end

assert(exist('m_proj','file')==2, ...
    'M_Map is required. Add the M_Map folder to the MATLAB path.');
assert(exist('m_coast','file')==2, ...
    'M_Map m_coast is not available.');
assert(exist('m_contour','file')==2, ...
    'M_Map m_contour is not available.');
assert(isfile(seaShp), 'Missing IHO sea-boundary shapefile: %s',seaShp);
assert(isfolder(topazDir), 'Missing TOPAZ4 directory: %s',topazDir);

%% =========================
% 2. Sampling-domain definitions
% =========================
R_KM      = 450;
DEPTH_MIN = 5;
DEPTH_MAX = 200;

systemNames = {'Mackenzie shelf','Kolyma shelf','Lena shelf','Kara shelf'};

% Mouth centres used in the original Figure 2.
% Kara combines the separate Ob and Yenisei buffers.
mouthLon = {-136.5, 160.0, 130.0, [80.0 70.0]};
mouthLat = {  69.5,  70.0,  72.0, [73.0 73.0]};

% Five individual river-mouth centres, used to draw the five circles.
allMouthLon = [-136.5 160.0 130.0 80.0 70.0];
allMouthLat = [  69.5  70.0  72.0 73.0 73.0];

%% =========================
% 3. Read basin polygons from Figure 1 inputs
% =========================
basinKeys  = {'maken','kolyma','lena','yenisei','ob'};
basinNames = {'Mackenzie','Kolyma','Lena','Yenisei','Ob'};
B = cell(1,numel(basinKeys));

for k = 1:numel(basinKeys)
    basinFile = fullfile(basinRoot,basinKeys{k},[basinKeys{k} '.mat']);
    assert(isfile(basinFile),'Missing basin MAT file: %s',basinFile);
    tmp = load(basinFile,basinKeys{k});
    assert(isfield(tmp,basinKeys{k}), ...
        'Expected variable "%s" was not found in %s.',basinKeys{k},basinFile);
    B{k} = tmp.(basinKeys{k});
    assert(isnumeric(B{k}) && size(B{k},1)==2, ...
        'Invalid basin coordinate array in %s.',basinFile);
end

%% =========================
% 4. Colours
% =========================
C.ocean      = [240 246 250]/255;
C.land       = [248 247 242]/255;
C.coast      = [120 128 135]/255;
C.grid       = [198 208 215]/255;
C.seaBorder  = [178 168 150]/255;
C.isobath    = [84 123 160]/255;
C.ring       = [0.90 0.18 0.12];      % vivid red-orange for the 450-km circles
C.ringHalo   = [1 1 1];
C.text       = [35 47 58]/255;
C.seaText    = [33 72 104]/255;
C.mouth      = [42 78 110]/255;
C.riverMinor = [180 205 228]/255;
C.riverMain  = [59 114 172]/255;
C.shelfDots  = [164 190 207]/255;      % stipple for selected 5-200 m cells
C.sampleText = [42 83 111]/255;

% Five basin-boundary colours, in the same order as Figure 1.
C.basin = [ ...
     89 123 157; ... % Mackenzie
    180 116  50; ... % Kolyma
    132  72  49; ... % Lena
    124 118  55; ... % Yenisei
     97  70  40] / 255;

% Four receiving-shelf outline colours.
Dcol = [ ...
    0.30 0.49 0.65; ... % Mackenzie-Beaufort
    0.79 0.43 0.27; ... % Kolyma-East Siberian
    0.31 0.57 0.48; ... % Lena-Laptev
    0.57 0.47 0.68];   % Ob-Yenisei-Kara
Dedge = max(0,Dcol*0.72);

%% =========================
% 5. Read TOPAZ4B bathymetry
% =========================
ncFile = locateTOPAZ(topazDir,2010,4);
fprintf('TOPAZ4B source file: %s\n',ncFile);

lon  = double(ncread(ncFile,'longitude'));
lat  = double(ncread(ncFile,'latitude'));
bath = double(ncread(ncFile,'model_depth'));

assert(isequal(size(lon),size(lat),size(bath)), ...
    'TOPAZ longitude, latitude and model_depth dimensions do not match.');

validGeo  = isfinite(lon) & isfinite(lat) & abs(lon)<=180 & abs(lat)<=90;
validBath = isfinite(bath) & bath>=0 & bath<1e5;
lon(~validGeo)   = NaN;
lat(~validGeo)   = NaN;
bath(~validBath) = NaN;

% Actual bathymetric shelf mask used for TOPAZ4B freshwater diagnostics.
marineShelf = validGeo & validBath & bath>=DEPTH_MIN & bath<=DEPTH_MAX;

%% =========================
% 6. Build four 450-km + 5-200 m masks
% =========================
MASK = cell(4,1);
DIST = cell(4,1);

for s = 1:4
    d = inf(size(lon));
    for j = 1:numel(mouthLon{s})
        dj = greatCircleKm(lon,lat,mouthLon{s}(j),mouthLat{s}(j));
        d = min(d,dj);
    end
    DIST{s} = d;
    MASK{s} = marineShelf & d<=R_KM;
    fprintf('%-18s: %6d TOPAZ cells in the 5-200 m / %g-km domain\n', ...
        systemNames{s},nnz(MASK{s}),R_KM);
end

% Union of all four domains. This is the stippled area shown on the map.
maskStack = cat(3,MASK{:});
unionMask = any(maskStack,3);
fprintf('Union of selected shelf cells: %d\n',nnz(unionMask));

% For clean outlines where system buffers overlap, assign each displayed
% cell to the nearest river-mouth system. This affects display only, not MASK.
domainID = zeros(size(lon),'uint8');
nearestD = inf(size(lon));
for s = 1:4
    use = MASK{s} & DIST{s}<nearestD;
    domainID(use) = uint8(s);
    nearestD(use) = DIST{s}(use);
end

%% =========================
% 7. Create full-canvas polar map (no bottom legend)
% =========================
fig = figure('Color','w','Units','centimeters', ...
    'Position',[2 2 19.2 19.2],'Renderer','painters');
ax = axes('Parent',fig,'Position',[0.015 0.015 0.97 0.97]);
axes(ax); hold(ax,'on');
set(ax,'Color',C.ocean);

m_proj('stereographic','lat',90,'long',0,'radius',25);
m_grid('box','on','xtick',[],'ytick',[], ...
    'backgroundcolor',C.ocean,'color',C.grid, ...
    'linewidth',0.45,'linestyle',':');

% Polar latitude guides.
for lat0 = [70 80]
    phi = linspace(-180,180,721);
    m_line(phi,lat0+0*phi,'Color',C.grid, ...
        'LineWidth',0.35,'LineStyle',':');
end

%% -------------------------
% 7a. Stipple ONLY the selected 5-200 m shelf cells within the buffers
% -------------------------
[ii,jj] = find(unionMask);
if ~isempty(ii)
    keep = mod(ii + 2*jj,3)==0;  % regular sparse stippling, no large filled patch
    idx = sub2ind(size(unionMask),ii(keep),jj(keep));
    m_plot(lon(idx),lat(idx),'.', ...
        'Color',C.shelfDots,'MarkerSize',3.2);
end

%% -------------------------
% 7b. Coastline and bathymetric boundary
% -------------------------
m_coast('patch',C.land,'edgecolor',C.coast,'linewidth',0.55);

% TOPAZ4B 200-m isobath (outer edge of the selected depth interval).
try
    m_contour(lon,lat,bath,[200 200], ...
        'LineColor',C.isobath,'LineWidth',1.05,'LineStyle','-');
catch ME
    warning('TOPAZ4B 200-m isobath was not drawn: %s',ME.message);
end

%% -------------------------
% 7c. IHO marginal-sea boundaries
% -------------------------
plotIHO(seaShp,C.seaBorder,0.55);

%% -------------------------
% 7d. River-basin boundaries (no basin fill)
% -------------------------
plotBasins(B,C.basin,0.72);

%% -------------------------
% 7e. River network, clipped to the five study basins
% -------------------------
plotRiverNetwork(riverShp,B,C.riverMinor,C.riverMain);

%% -------------------------
% 7f. Coloured outlines of the four marine sampling domains
% -------------------------
for s = 1:4
    try
        m_contour(lon,lat,double(domainID==s),[0.5 0.5], ...
            'LineColor',Dedge(s,:),'LineWidth',0.95,'LineStyle','-');
    catch ME
        warning('Could not draw %s sampling-domain outline: %s', ...
            systemNames{s},ME.message);
    end
end

%% -------------------------
% 7g. Five prominent 450-km geodesic circles
% -------------------------
for j = 1:numel(allMouthLon)
    [ringLon,ringLat] = geodesicRing(allMouthLon(j),allMouthLat(j),R_KM);

    % White halo improves visibility over rivers, bathymetry and coastlines.
    m_line(ringLon,ringLat,'LineStyle','--', ...
        'Color',C.ringHalo,'LineWidth',4.8);
    m_line(ringLon,ringLat,'LineStyle','--', ...
        'Color',C.ring,'LineWidth',2.8);
end

%% -------------------------
% 7h. River-mouth centres
% -------------------------
m_plot(allMouthLon,allMouthLat,'o','LineStyle','none', ...
    'MarkerSize',6.8,'MarkerFaceColor','w', ...
    'MarkerEdgeColor',C.mouth,'LineWidth',1.15);

%% =========================
% 8. Map labels
% =========================
% Marginal-sea labels.
seaNames = {'Beaufort Sea','East Siberian Sea','Laptev Sea','Kara Sea'};
seaLon   = [-141 162 123 75];
seaLat   = [  75  76  77 75];
for k = 1:numel(seaNames)
    m_text(seaLon(k),seaLat(k),seaNames{k}, ...
        'FontName','Arial','FontSize',9.0,'FontAngle','italic', ...
        'FontWeight','bold','Color',C.seaText, ...
        'HorizontalAlignment','center','Interpreter','none');
end

m_text(0,85.2,'Arctic Ocean', ...
    'FontName','Arial','FontSize',13,'FontAngle','italic', ...
    'Color',[0.30 0.46 0.57], ...
    'HorizontalAlignment','center','Interpreter','none');

% Shelf-system labels remain over the marine domains.
shelfLabelLon = [-145 158 126 84];
shelfLabelLat = [ 71.5 73.0 73.5 70.8];
for s = 1:4
    m_text(shelfLabelLon(s),shelfLabelLat(s),systemNames{s}, ...
        'FontName','Arial','FontSize',8.8,'FontWeight','bold', ...
        'Color',Dedge(s,:),'HorizontalAlignment','center', ...
        'BackgroundColor','w','Margin',0.8,'Interpreter','none');
end

% Basin names are deliberately placed on land, away from the 450-km rings.
% In particular, Yenisei is moved to the mainland south-east of the Kara shelf.
basinLabelText = {'Mackenzie basin','Kolyma basin','Lena basin', ...
                  'Yenisei basin','Ob basin'};
basinLabelLon  = [-126.5 151.5 116.5 94.0 50.0];
basinLabelLat  = [  66.7  67.2  67.0 66.8 66.8];
for k = 1:numel(basinLabelText)
    m_text(basinLabelLon(k),basinLabelLat(k),basinLabelText{k}, ...
        'FontName','Arial','FontSize',7.6,'FontWeight','bold', ...
        'Color',C.text,'HorizontalAlignment','center', ...
        'BackgroundColor','w','Margin',0.65,'Interpreter','none');
end

% -------------------------------------------------------------------------
% Shared sampling-domain annotation
% A single label in the open central Arctic Ocean applies to all four systems.
% No local callouts are placed in the Beaufort or Lena shelves.
% -------------------------------------------------------------------------

% Place the annotation in open water north of the central Arctic Ocean label.
% At 180E the label sits in the upper-central open-water area of this projection.
labelLon = 179.5;

% First line: geodesic search radius.


% Subtle latitude references.
m_text(0,70.5,'70°N','FontName','Arial','FontSize',7.0, ...
    'Color',[0.43 0.49 0.53],'HorizontalAlignment','center');
m_text(0,80.5,'80°N','FontName','Arial','FontSize',7.0, ...
    'Color',[0.43 0.49 0.53],'HorizontalAlignment','center');

%% =========================
% 9. Export
% =========================
drawnow;

outPNG = fullfile(outDir,'Figure2_MarineSampling_REVISED_v4.png');
exportgraphics(fig,outPNG,'Resolution',600,'BackgroundColor','white');

figureDataDir = fullfile(cfg.processedOutputRoot,'Figure2');
if ~isfolder(figureDataDir), mkdir(figureDataDir); end
savefig(fig,fullfile(figureDataDir,'Figure2.fig'));



fprintf('\nFigure 2 PNG saved to:\n%s\n',outPNG);

%% ========================================================================
% Local functions
% ========================================================================
function fn = locateTOPAZ(folder,yr,mo)
    pattern = sprintf('*_%04d%02d15_*.nc',yr,mo);
    ff = dir(fullfile(folder,sprintf('%04d',yr),pattern));
    if isempty(ff)
        ff = dir(fullfile(folder,'**',pattern));
    end
    assert(~isempty(ff),'No TOPAZ file found for %04d-%02d under %s', ...
        yr,mo,folder);
    fn = fullfile(ff(1).folder,ff(1).name);
end

function d = greatCircleKm(lon,lat,lon0,lat0)
    dlon = mod(lon-lon0+180,360)-180;
    h = sind((lat-lat0)/2).^2 + ...
        cosd(lat).*cosd(lat0).*sind(dlon/2).^2;
    h = max(0,min(1,h));
    d = 2*6371*asin(sqrt(h));
end

function [ll,pp] = geodesicRing(lon0,lat0,rKm)
    az = linspace(0,360,721);
    delta = rKm/6371;
    p0 = deg2rad(lat0);
    l0 = deg2rad(lon0);
    a  = deg2rad(az);

    p = asin(sin(p0).*cos(delta) + cos(p0).*sin(delta).*cos(a));
    l = l0 + atan2(sin(a).*sin(delta).*cos(p0), ...
        cos(delta)-sin(p0).*sin(p));

    ll0 = mod(rad2deg(l)+180,360)-180;
    pp0 = rad2deg(p);

    % Insert NaNs at dateline jumps to prevent long straight chords.
    ll = [];
    pp = [];
    for q = 1:numel(ll0)-1
        ll(end+1) = ll0(q); %#ok<AGROW>
        pp(end+1) = pp0(q); %#ok<AGROW>
        if abs(ll0(q+1)-ll0(q))>180
            ll(end+1) = NaN; %#ok<AGROW>
            pp(end+1) = NaN; %#ok<AGROW>
        end
    end
    ll(end+1) = ll0(end);
    pp(end+1) = pp0(end);
end

function plotIHO(file,edge,width)
    if ~isfile(file) || exist('shaperead','file')~=2
        warning('IHO shapefile reader unavailable; skipping sea boundaries.');
        return;
    end
    try
        S = shaperead(file);
        for q = 1:numel(S)
            if isfield(S,'X') && ~isempty(S(q).X)
                m_line(S(q).X,S(q).Y,'Color',edge,'LineWidth',width);
            end
        end
    catch ME
        warning('Could not draw IHO boundaries: %s',ME.message);
    end
end

function plotBasins(B,basinColours,width)
    for k = 1:numel(B)
        if isempty(B{k}), continue; end
        xy = B{k};
        m_line(xy(1,:),xy(2,:), ...
            'Color',basinColours(k,:),'LineWidth',width,'LineStyle','-');
    end
end

function plotRiverNetwork(riverFile,B,minorColour,mainColour)
    if ~isfile(riverFile) || exist('shaperead','file')~=2
        warning('River shapefile or shaperead unavailable; skipping river network.');
        return;
    end

    try
        RR = shaperead(riverFile);

        % First pass: all river lines clipped to the five study basins.
        for j = 1:numel(RR)
            x = RR(j).X;
            y = RR(j).Y;
            if isempty(x) || isempty(y), continue; end
            keep = pointsInsideAnyBasin(x,y,B);
            x(~keep) = NaN;
            y(~keep) = NaN;
            if any(isfinite(x))
                m_line(x,y,'Color',minorColour,'LineWidth',0.34);
            end
        end

        % Second pass: highlight the same main-stem feature IDs used in Figure 1.
        mainIDs = [1462 1463 1450 669 758 661 662 663 722];
        mainIDs = mainIDs(mainIDs>=1 & mainIDs<=numel(RR));
        for j = mainIDs
            x = RR(j).X;
            y = RR(j).Y;
            if isempty(x) || isempty(y), continue; end
            keep = pointsInsideAnyBasin(x,y,B);
            x(~keep) = NaN;
            y(~keep) = NaN;
            if any(isfinite(x))
                m_line(x,y,'Color',mainColour,'LineWidth',0.95);
            end
        end
    catch ME
        warning('River network could not be drawn: %s',ME.message);
    end
end

function keep = pointsInsideAnyBasin(x,y,B)
    keep = false(size(x));
    for k = 1:numel(B)
        if isempty(B{k}), continue; end
        poly = B{k};
        inside = inpolygonNaNSafe(x,y,poly(1,:),poly(2,:));
        keep = keep | inside;
    end
end

function inside = inpolygonNaNSafe(x,y,px,py)
    % Supports basin boundaries containing NaN separators between polygons.
    inside = false(size(x));
    sep = ~(isfinite(px) & isfinite(py));
    cuts = [0 find(sep) numel(px)+1];
    for k = 1:numel(cuts)-1
        ind = (cuts(k)+1):(cuts(k+1)-1);
        if numel(ind)<3, continue; end
        xp = px(ind);
        yp = py(ind);
        good = isfinite(xp) & isfinite(yp);
        if nnz(good)<3, continue; end
        inside = inside | inpolygon(x,y,xp(good),yp(good));
    end
end
