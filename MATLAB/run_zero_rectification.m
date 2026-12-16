function run_zero_rectification(outDir,freeze,in)
%RUN_ZERO_RECTIFICATION Correct the 28 original JPEGs onto the unloaded face.
% Set freeze=true to write into Z_frozen and reuse the first
% frontal pose on every frame as the motion-compensation off control.

here = fileparts(mfilename('fullpath'));
repo = fileparts(here);
photoDir = fullfile(repo,'data','photo_zero');
poseDir = fullfile(repo,'Python','analysis','inputs');
if freeze, outDir = fullfile(outDir,'Z_frozen');
else, outDir = fullfile(outDir,'Z'); end
if ~isfolder(outDir), mkdir(outDir); end
assert(isequal(in.ImageSize,[6144 8192]),'Expected native 8192 by 6144 images.');
pose = readtable(fullfile(poseDir,'Z_camera_poses.csv'),'TextType','string');
plane = jsondecode(fileread(fullfile(poseDir,'Z_plane.json')));
assert(height(pose)==28 && numel(unique(pose.filename))==28 && ...
       isequal(sort(pose.group),repelem((1:7)',4)), 'Expected seven groups of four.');
assert(pose.filename(1)==string(plane.first_view),'Expected first frontal exposure.');
assert(abs(plane.tag_black_edge_mm-28.7)<1e-6,'Expected measured 28.7 mm scale.');
coeff = plane.a_b_c;
% Preserve the original material points and image grid under the measured tag scale.
lengthFactor = plane.tag_black_edge_mm / 30;
spacing = 0.125 * lengthFactor;
[x,y] = meshgrid((40:0.125:335) * lengthFactor, (-12:0.125:63) * lengthFactor);
world = [x(:), y(:), coeff(1)*x(:) + coeff(2)*y(:) + coeff(3)];
grid = struct('mm_per_pixel',spacing,'x_at_col1_mm',x(1),'y_at_row1_mm',y(1), ...
              'width_px',size(x,2),'height_px',size(x,1),'tag_black_edge_mm',plane.tag_black_edge_mm);
fid = fopen(fullfile(outDir,'grid.json'),'w');
assert(fid >= 0,'Cannot open grid.json.');
fprintf(fid,'%s\n',jsonencode(grid,'PrettyPrint',true));
fclose(fid);
image = strings(height(pose),1);
pose_file = image;
for k = 1:height(pose)
    if freeze, i = 1; else, i = k; end
    R = reshape(pose{i,{'R11','R12','R13','R21','R22','R23','R31','R32','R33'}},3,3).';
    t = pose{i,{'tx','ty','tz'}}.';
    uv = project_water_points(world,R,t,in);
    original = im2gray(imread(fullfile(photoDir,pose.filename(k))));
    assert(isequal(size(original),in.ImageSize),'JPEG resolution mismatch.');
    pixels = interp2(single(original),single(reshape(uv(:,1),size(x))), ...
                     single(reshape(uv(:,2),size(y))),'linear',0);
    image(k) = replace(pose.filename(k),".jpg",".png");
    pose_file(k) = pose.filename(i);
    imwrite(uint8(pixels),fullfile(outDir,image(k)));
end
manifest = table(pose.filename,pose.group,pose.view,pose.state,image,pose_file, ...
                 'VariableNames',{'filename','group','view','state','image','pose_file'});
writetable(manifest, fullfile(outDir,'manifest.csv'));
end
