function context = loadPPBasinContext()
% Catchment outlines and Natural Earth river lines for the two map rows.
cfg = openresearch_config();
root = cfg.basinRoot;
riverFile = cfg.riverShapefile;
features = shaperead(riverFile);
features = features(startsWith(strtrim(string({features.featurecla})), ...
    "River",'IgnoreCase',true));
riverNames = strtrim(erase(string({features.name}),char(0)));

keys = {'kolyma','lena'};
for row = 1:numel(keys)
    key = keys{row};
    basin = load(fullfile(root,key,[key '.mat']),key);
    outline = basin.(key);
    lonLim = [min(outline(1,:)),max(outline(1,:))];
    latLim = [min(outline(2,:)),max(outline(2,:))];
    segments = {};
    for f = 1:numel(features)
        lon = features(f).X;
        lat = features(f).Y;
        if ~any(lon>=lonLim(1) & lon<=lonLim(2) & lat>=latLim(1) & lat<=latLim(2))
            continue;
        end
        % Main channels can extend past the land outline into the delta.
        if ~strcmpi(riverNames(f),key)
            inside = inpolygon(lon,lat,outline(1,:),outline(2,:));
            lon(~inside) = NaN;
            lat(~inside) = NaN;
        end
        valid = isfinite(lon) & isfinite(lat);
        if any(valid(1:end-1) & valid(2:end))
            segments{end+1} = [lon;lat]; %#ok<AGROW>
        end
    end
    context(row).Outline = outline;
    context(row).Rivers = segments;
end
end
