function outDir = run_rectification(outDir)
%RUN_RECTIFICATION Rebuild the unloaded controls and the bottle images.
% From the project root: addpath('MATLAB'); run_rectification
% Choose an output folder with run_rectification(fullfile(tempdir,'dic_run')).
here = fileparts(mfilename('fullpath'));
if nargin < 1, outDir = fullfile(here,'work'); end
if ~isfolder(outDir), mkdir(outDir); end
jsonFile = fullfile(fileparts(here),'Python','analysis','inputs','calibration.json');
in = export_calibration_mat(jsonFile,fullfile(outDir,'intrinsics.mat'));
fprintf('Unloaded images with pose updated in each exposure...\n');
run_zero_rectification(outDir,false,in);
fprintf('Unloaded images with the first frontal pose held constant...\n');
run_zero_rectification(outDir,true,in);
fprintf('Bottle series, including unloaded reference...\n');
run_water_matlab_rectification(outDir,in);
fprintf('Output folder: %s\n',outDir);
end
