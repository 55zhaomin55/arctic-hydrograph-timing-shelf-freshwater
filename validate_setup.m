function ok = validate_setup()
%VALIDATE_SETUP Report missing inputs and optional MATLAB dependencies.
cfg = openresearch_config();
items = {
    'TOPAZ4 directory', cfg.topazDir, true
    'ESA CCI directory', cfg.esaDir, true
    'ArcticGRO MAT file', cfg.riverMat, false
    'ERA5 wind file', cfg.windFile, false
    'basin directory', cfg.basinRoot, true
    'IHO sea shapefile', cfg.seaShapefile, false
    'Natural Earth river shapefile', cfg.riverShapefile, false
};
missing = false(size(items,1),1);
fprintf('Data root: %s\n',cfg.dataRoot);
fprintf('Output root: %s\n\n',cfg.outputRoot);
for k=1:size(items,1)
    if items{k,3}
        present = isfolder(items{k,2});
    else
        present = isfile(items{k,2});
    end
    missing(k) = ~present;
    fprintf('[%s] %-31s %s\n',mark(present),items{k,1},items{k,2});
end
fprintf('\n[%s] M_Map (required by map figures)\n',mark(exist('m_proj','file')==2));
fprintf('[%s] Mapping Toolbox shaperead\n',mark(exist('shaperead','file')==2));
ok = ~any(missing);
if ~ok
    fprintf('\nSome inputs are missing. See DATA.md for the required layout.\n');
end
end

function value = mark(tf)
if tf, value='OK'; else, value='--'; end
end
