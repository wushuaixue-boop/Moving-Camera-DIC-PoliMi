function intrinsics = export_calibration_mat(jsonFile, matFile)
%EXPORT_CALIBRATION_MAT Export the checkerboard calibration for use in MATLAB.
% The submission runner supplies the shared calibration JSON. A MAT file is optional.
% R and t map board coordinates to camera coordinates as Xcamera = R*Xboard+t.
% See origin_reference for the meaning of the board frame in each photograph.

c = jsondecode(fileread(jsonFile));
imageSize = double(reshape(c.image_size_wh([2 1]), 1, 2));
distortion = double(c.distortion(:).');
assert(numel(distortion) == 5, 'Expected [k1 k2 p1 p2 k3].');
% The original cameraIntrinsicsFromOpenCV call requires Computer Vision
% Toolbox. For the zero-skew, five-parameter camera used here the same
% fields can be read explicitly. Pixel (0,0) in OpenCV is (1,1) in MATLAB.
K = double(c.K);
assert(K(1,2)==0 && K(2,1)==0 && isequal(K(3,:),[0 0 1]),'Expected zero skew.');
intrinsics.ImageSize = imageSize;
intrinsics.FocalLength = [K(1,1),K(2,2)];
intrinsics.PrincipalPoint = [K(1,3),K(2,3)] + 1;
intrinsics.RadialDistortion = distortion([1 2 5]);
intrinsics.TangentialDistortion = distortion([3 4]);

if nargin < 2, return; end
views = c.views;
output.intrinsics = intrinsics;
output.fileNames = string({views.filename}).';
output.R_board_to_camera = cat(3, views.R_board_to_camera);
output.t_board_to_camera_mm = reshape([views.t_board_to_camera_mm], 3, []).';
output.camera_center_board_mm = reshape([views.camera_center_board_mm], 3, []).';
if isfield(views, 'origin_reference')
    output.origin_reference = string({views.origin_reference}).';
end
if isfield(c, 'square_mm')
    output.square_mm = c.square_mm;
end
save(matFile, '-struct', 'output');
end
