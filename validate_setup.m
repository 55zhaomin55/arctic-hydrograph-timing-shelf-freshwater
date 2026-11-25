function ok = validate_setup()
%VALIDATE_SETUP Report missing inputs and optional MATLAB dependencies.
cfg = openresearch_config();
items = {
    'TOPAZ4 directory', cfg.topazDir, true
    'ESA CCI directory', cfg.esaDir, true
    'ArcticGRO corrected MAT file', cfg.riverMat, false
    'ArcticGRO daily discharge MAT', cfg.dailyDischargeMat, false
    'ERA5 wind file', cfg.windFile, false
    'basin directory', cfg.basinRoot, true
    'IHO sea shapefile', cfg.seaShapefile, false
    'Natural Earth river shapefile', cfg.riverShapefile, false
};
missing = false(size(items,1),1);
fprintf('Data root: %s\n',cfg.dataRoot);
fprintf('Preprocessing output root: %s\n\n',cfg.processedOutputRoot);
for k=1:size(items,1)
    if items{k,3}
        present = isfolder(items{k,2});
    else
        present = isfile(items{k,2});
    end
    missing(k) = ~present;
    fprintf('[%s] %-31s %s\n',mark(present),items{k,1},items{k,2});
end
for basin = {'maken','kolyma','lena','yenisei','ob'}
    name = basin{1};
    file = fullfile(cfg.basinRoot,name,[name '.mat']);
    present = isfile(file);
    missing(end+1) = ~present; %#ok<AGROW>
    fprintf('[%s] %-31s %s\n',mark(present),'Basin MAT',file);
end
missing(end+1) = ~isfile(cfg.kolymaBasinMat);
for shape = {cfg.seaShapefile,cfg.riverShapefile}
    [folder,stem] = fileparts(shape{1});
    for ext = {'.dbf','.shx'}
        file = fullfile(folder,[stem ext{1}]);
        present = isfile(file);
        missing(end+1) = ~present; %#ok<AGROW>
        fprintf('[%s] %-31s %s\n',mark(present),'Shapefile sidecar',file);
    end
end
hasMMap = exist('m_proj','file')==2 && exist('m_coast','file')==2;
hasMapping = exist('shaperead','file')==2 && license('test','map_toolbox');
hasStatistics = exist('tinv','file')==2 && license('test','statistics_toolbox');
fprintf('\n[%s] M_Map (required by map figures)\n',mark(hasMMap));
fprintf('[%s] Mapping Toolbox shaperead\n',mark(hasMapping));
fprintf('[%s] Statistics and Machine Learning Toolbox (Figure 6)\n',mark(hasStatistics));
ok = ~any(missing) && hasMMap && hasMapping && hasStatistics;
if ~ok
    fprintf('\nSome inputs or software dependencies are missing. See DATA.md for the required layout.\n');
end
end

function value = mark(tf)
if tf, value='OK'; else, value='--'; end
end
