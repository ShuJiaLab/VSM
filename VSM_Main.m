clc;clear;close all
addpath('D:\GaTech Dropbox\Gao Zijun\Jia Lab\My paper\3D RNP\CODE\gaussian_filtered');
addpath('D:\GaTech Dropbox\Gao Zijun\Jia Lab\My paper\3D RNP\CODE\RNP');
addpath('D:\GaTech Dropbox\Gao Zijun\Jia Lab\My paper\3D RNP\CODE\RobustPCA');
addpath('D:\GaTech Dropbox\Gao Zijun\Jia Lab\My paper\3D RNP\CODE\Other Functions');
%% read before you run
% This code reproduces the main results of our Volumetric Scattering
% Microscopy (VSM) framework. Example data corresponding to Figure 1a
% in our paper are provided so that users can explore and test the
% reconstruction pipeline.


% Data can be found at: https://doi.org/10.6084/m9.figshare.31378828

% This code is built upon several pioneering works. If you find our
% implementation useful, please cite our paper as well as the
% foundational works listed below:

% 1. Fluorescence microscopy through scattering media with robust matrix factorization
% 2. Large field-of-view non-invasive imaging through scattering layers using fluctuating random illumination
% 3. Patch deconvolution for Fourier light-field microscopy



%% load image
path_img = 'D:\GaTech Dropbox\Gao Zijun\Jia Lab\My paper\3D RNP';
img_fmt  = '.tif';
img_name = 'Tape594-001';
img_read = [path_img,'\',img_name,img_fmt];
image = tiffreadVolume(img_read);
cd(path_img);

img_GT   = 'GT-001'; % 'GT file name, if applicable';
path_GT  = 'D:\GaTech Dropbox\Gao Zijun\Jia Lab\My paper\3D RNP';
img_GT_read = [path_GT,'\',img_GT,img_fmt];
GT_element = tiffreadVolume(img_GT_read);
GT_element = mean(GT_element,3);

path_cor = 'D:\GaTech Dropbox\Gao Zijun\Jia Lab\My paper\3D RNP\CODE'; % this step for VSM reconstruction is solely for quick cropping
% if you don't have it, you can manualy crop each elemental image. It won't
% affect the reconstruction quality.
cor_name = 'May_coordinates_3'; % provided so you can repeat our result
cor_fmt  = '.mat';
cor_load = [path_cor,'\',cor_name,cor_fmt];
load(cor_load)
%% system parameter input
Flambda = .610;  % .510 / .610
k=2*pi/Flambda; % wavelength (micons) and wave number
mag = 3;
ps = 6.5/mag; % Pixels size (microns)
NA_obj = 0.3; % effective NA of FLFM, no need to be very accurate.
% e.g.: obj used in this project is 0.5, and any reasonable number smaller than
% 0.5 is fine
NAs = 0.3;

%% crop the elemental image from the whole image 
crop_size = 160; % need to be devided by 4

% when all images are toward center, use negative number
% use positive number when all images are toward edge
out_of_focus_shift = 5;
out_of_focus_degree = 0; 
out_of_focus = out_of_focus_degree * out_of_focus_shift;

% this shift is just to put all images to the center
x_shift = 10; % make the whole object to the center
x_shift_degree = 0; % slide the window for stitching
x_shift_final = x_shift + crop_size/2 * x_shift_degree; 
y_shift = 20;
y_shift_degree = 0; % slide the window for stitching
y_shift_final = y_shift + crop_size/2 * y_shift_degree;


pos_top =    [peak_coords(2,1) - out_of_focus + y_shift_final, peak_coords(2,2) + x_shift_final];
pos_left =   [peak_coords(4,1) + y_shift_final               , peak_coords(4,2) - out_of_focus + x_shift_final];
pos_center = [peak_coords(5,1) + y_shift_final               , peak_coords(5,2)                + x_shift_final];
pos_right =  [peak_coords(6,1) + y_shift_final               , peak_coords(6,2) + out_of_focus + x_shift_final];
pos_bottom = [peak_coords(8,1) + out_of_focus + y_shift_final, peak_coords(8,2) + x_shift_final];



element_top_img = image(pos_top(1) - ceil(crop_size/2)+1:pos_top(1) + ceil(crop_size/2), pos_top(2) - ceil(crop_size/2)+1:pos_top(2) + ceil(crop_size/2), :);
element_left_img = image(pos_left(1) - ceil(crop_size/2)+1:pos_left(1) + ceil(crop_size/2), pos_left(2) - ceil(crop_size/2)+1:pos_left(2) + ceil(crop_size/2), :);
element_center_img = image(pos_center(1) - ceil(crop_size/2)+1:pos_center(1) + ceil(crop_size/2), pos_center(2) - ceil(crop_size/2)+1:pos_center(2) + ceil(crop_size/2), :);
element_right_img = image(pos_right(1) - ceil(crop_size/2)+1:pos_right(1) + ceil(crop_size/2), pos_right(2) - ceil(crop_size/2)+1:pos_right(2) + ceil(crop_size/2), :);
element_bottom_img = image(pos_bottom(1) - ceil(crop_size/2)+1:pos_bottom(1) + ceil(crop_size/2), pos_bottom(2) - ceil(crop_size/2)+1:pos_bottom(2) + ceil(crop_size/2), :);

figure;
element_names = {'top', 'left', 'center', 'right', 'bottom'};
for idx = 1:5
    subplot(2, 3, idx);
    img = eval(sprintf('element_%s_img', element_names{idx}));
    if ndims(img) == 3
        imshow(mean(img, 3), []);
    else
        imshow(img, []);
    end
    title(sprintf('element %s', element_names{idx}));
end

%% crop the ground truth image - ignore this step if you don't have GT
GT_cropsize = 160;
half_crop = floor(GT_cropsize / 2);

% Define GT positions for the 5 used elements
GT_positions = {
    [peak_coords(2,1),peak_coords(2,2)];  % top
    [peak_coords(4,1),peak_coords(4,2)];  % left
    [peak_coords(5,1),peak_coords(5,2)];  % center
    [peak_coords(6,1),peak_coords(6,2)];  % right
    [peak_coords(8,1),peak_coords(8,2)];  % bottom
};
GT_labels = {'top', 'left', 'center', 'right', 'bottom'};

% Loop through each element and crop
for idx = 1:length(GT_labels)
    center = GT_positions{idx};
    y_center = center(1);
    x_center = center(2);

    y_start = y_center - half_crop;
    y_end   = y_center + half_crop;
    x_start = x_center - half_crop;
    x_end   = x_center + half_crop;

    % Crop the image
    cropped = GT_element(y_start:y_end, x_start:x_end, :);

    % Generate variable names and assign
    label = GT_labels{idx};
    eval(sprintf('cropped_GT_%s = cropped;', label));
    eval(sprintf('x_start_%s = x_start;', label));
    eval(sprintf('x_end_%s = x_end;', label));
    eval(sprintf('y_start_%s = y_start;', label));
    eval(sprintf('y_end_%s = y_end;', label));
end

figure;
for idx = 1:length(GT_labels)
    label = GT_labels{idx};
    subplot(2, 3, idx);
    eval(sprintf('img_crop = cropped_GT_%s;', label));
    imshow(img_crop, []);colormap hot
    title(sprintf('GT %s', label));
end

%% gaussian filter

threshold_value = 0.3; % set the threshold for the supporting frequency
lp = low_pass_calculation(element_top_img, threshold_value, ps, Flambda, mag, NA_obj, NAs);
hp = 1.5; % For Keyi's setup, this number is 1.5
height = 1;

labels = {'top', 'left', 'center', 'right', 'bottom'};

for idx = 1:length(labels)
    label = labels{idx};
    imgData = eval(sprintf('element_%s_img', label));
    [imgData_Filtered, filter_mask] = gauss_filter(imgData, height, hp, lp);
    eval(sprintf('element_%s_Filtered = imgData_Filtered;', label));
end

close all;
figure;
for idx = 1:length(labels)
    label = labels{idx};
    subplot(2, 3, idx);
    img = eval(sprintf('element_%s_Filtered', label));
    if ndims(img) == 3
        imshow(mean(img, 3), []);
    else
        imshow(img, []);
    end
    title(sprintf('element\\_%s\\_Filtered', label));
end

%% RPCA
PCA_Sparsity = 10; % 10 for beads and cell result using tape as a scattering medium
FLFsub_num_dia = 1;
close all
for idx = 1:length(labels)
    label = labels{idx};
    imgData = eval(sprintf('element_%s_Filtered', label));
    imgData_Sparse = RPCA(imgData, PCA_Sparsity, FLFsub_num_dia);
    eval(sprintf('element_%s_Sparse = imgData_Sparse;', label));
end

figure;
for idx = 1:length(labels)
    label = labels{idx};
    subplot(2, 3, idx);
    img = eval(sprintf('element_%s_Sparse', label));
    if ndims(img) == 3
        imshow(mean(img, 3), []);
    else
        imshow(img, []);
    end
    title(sprintf('element\\_%s\\_Sparse', label));
end

% reshape sparse data
for idx = 1:length(labels)
    label = labels{idx};
    sparseData = eval(sprintf('element_%s_Sparse', label));
    Reshape_Sparse = SparseReshape(sparseData);
    eval(sprintf('Reshape_element_%s_Sparse = Reshape_Sparse;', label));
    fprintf('Reshaping element image: %s\n', label);
end


% NMF step
% In this version of code, I will use the center elemental image as 
% reference for rank estimation, won't go over all rank for all elemental image
% so, the rank could be not very accurate, but still in the good rec range

ini_rank =22;
step_size = 2;
final_rank =30;
EstimatedRanks = struct();


label = labels{3};
fprintf('Processing element_%s...\n', label);
ref_stack = eval(sprintf('Reshape_element_%s_Sparse', label));
cellName = sprintf('NMFcell_element_%s', label);
eval([cellName ' = cell(final_rank, 2);']);

for i = ini_rank:step_size:final_rank
    fprintf('  Current rank is %d.\n', i);
    opt = statset('MaxIter', 30, 'Display', 'final');
    [W0, H0] = nnmf(ref_stack, i, 'Replicates', 5, 'options', opt, 'algorithm', 'mult');
    opt = statset('MaxIter', 200, 'Display', 'iter', 'TolFun', 1e-6);
    [Wtemp, Htemp, Dtemp] = nnmf(ref_stack, i, 'W0', W0, 'H0', H0, 'options', opt, 'algorithm', 'als');
    eval([cellName '{i,1} = Htemp;']);
    eval([cellName '{i,2} = Dtemp;']);

    if i == ini_rank
        D = Dtemp;
        EstimatedNumber = i;
        fprintf('    Initial RMSE for %s: %.4f | Initial rank: %d', label, D, i);
    else
        if Dtemp < D
            D = Dtemp;
            EstimatedNumber = i;
            fprintf('    Updated RMSE for %s: %.4f | Updated rank: %d', label, D, i);
        else
            fprintf('    RMSE not decreasing for %s. Current estimated rank: %d', label, EstimatedNumber);
        end
    end
end

EstimatedRanks.(label) = EstimatedNumber;
fprintf('==== Finished element_%s | Best rank = %d ====\n\n', label, EstimatedNumber);

half_range = 4;
ini_rank2   = EstimatedNumber - half_range;
final_rank2 = EstimatedNumber + half_range;

labels2 = {'top', 'left', 'right', 'bottom'};
for idx = 1:length(labels2)
    label = labels2{idx};
    fprintf('Processing element_%s...\n', label);
    ref_stack = eval(sprintf('Reshape_element_%s_Sparse', label));
    cellName = sprintf('NMFcell_element_%s', label);
    eval([cellName ' = cell(final_rank, 2);']);

    for i = ini_rank2:step_size:final_rank2
        fprintf('  Current rank is %d.\n', i);
        opt = statset('MaxIter', 30, 'Display', 'final');
        [W0, H0] = nnmf(ref_stack, i, 'Replicates', 5, 'options', opt, 'algorithm', 'mult');
        opt = statset('MaxIter', 200, 'Display', 'iter', 'TolFun', 1e-6);
        [Wtemp, Htemp, Dtemp] = nnmf(ref_stack, i, 'W0', W0, 'H0', H0, 'options', opt, 'algorithm', 'als');
        eval([cellName '{i,1} = Htemp;']);
        eval([cellName '{i,2} = Dtemp;']);

        if i == ini_rank2
            D = Dtemp;
            EstimatedNumber = i;
            fprintf('    Initial RMSE for %s: %.4f | Initial rank: %d', label, D, i);
        else
            if Dtemp < D
                D = Dtemp;
                EstimatedNumber = i;
                fprintf('    Updated RMSE for %s: %.4f | Updated rank: %d', label, D, i);
            else
                fprintf('    RMSE not decreasing for %s. Current estimated rank: %d', label, EstimatedNumber);
            end
        end
    end

    EstimatedRanks.(label) = EstimatedNumber;
    fprintf('==== Finished element_%s | Best rank = %d ====\n\n', label, EstimatedNumber);
end
save('NMF_EstimatedRanks.mat', 'EstimatedRanks');


%% Reconstruction
global xpixel ypixel
xpixel = 2 * crop_size;
ypixel = 2 * crop_size;

best_rank = struct();

%% top
top_rank = EstimatedRanks.top;
best_rank.top = top_rank;
M_top = cell(top_rank, 1);
H_top = NMFcell_element_top{top_rank,1};
figure;
for kk = 1:top_rank
    tempFP = reshape(H_top(kk, :), xpixel/2, ypixel/2);
    tempFP = padarray(tempFP, [xpixel/4, ypixel/4], 0);
    M_top{kk} = tempFP;
    subplot(ceil(sqrt(top_rank)), ceil(sqrt(top_rank)), kk);
    imshow(M_top{kk}, []); colormap hot; title(['FingerPrint\_#', num2str(kk)]);
end

O_top = cell(top_rank, 1);
recon_image = zeros(xpixel, ypixel, top_rank);
Maximum_intensity = zeros(top_rank,top_rank);
xx = zeros(top_rank,top_rank);
yy = zeros(top_rank,top_rank);
noise_lvl = 1;

for k = 1:top_rank
    PSF = M_top{k};
    for i = 1:top_rank
        recon_image(:,:,i) = deconvwnr(M_top{i}, PSF, noise_lvl);
        threshold_intensity = max(recon_image(:,:,i), [], 'all') * 0.3;
        binary_mask = recon_image(:,:,i) > threshold_intensity;
        recon_image(:,:,i) = recon_image(:,:,i) .* binary_mask;
        [xx_temp, yy_temp] = find(recon_image(:,:,i) == max(recon_image(:,:,i), [], 'all'));
        if numel(xx_temp) > 1 || numel(yy_temp) > 1
            xx(i,k) = NaN;
            yy(i,k) = NaN;
        else
            xx(i,k) = floor(mean(xx_temp));
            yy(i,k) = floor(mean(yy_temp));
        end
        Maximum_intensity(i,k) = max(recon_image(:,:,i), [], 'all');
    end
    O_top{k} = sum(recon_image, 3);
end

figure;
for jj = 1:top_rank
    subplot(ceil(sqrt(top_rank)), ceil(sqrt(top_rank)), jj);
    imshow(O_top{jj}, []); colormap hot; title(['top_O\_#', num2str(jj)]);
end
%% stich top 
% when assemble all emitters together, be careful about the selection of
% the 'first_pattern'.
% Make sure choose the index of first_pattern with the best quality
Size = 1000;
First_pattern = 4;
[Reached_Pattern, Global_image_top, SNormlized_Maximum_intensity, num] = mergeimages(Maximum_intensity, O_top, top_rank, xx, yy, xpixel, ypixel, First_pattern, Size);
[Reached_Pattern, Global_image_top, SNormlized_Maximum_intensity, num] = mergeimages(Maximum_intensity, O_top, top_rank, xx, yy, xpixel, ypixel, First_pattern, Size);
figure;
imshow(Global_image_top(Size/2+(-Size/4:Size/4), Size/2+(-Size/4:Size/4)), []); colormap hot
title('Global image top');
cropped_data_imgs = cell(1,5);

cropped_data_imgs{1} = Global_image_top(Size/2+(-200:200), Size/2+(-200:200));
cropped_data_imgs{1}(cropped_data_imgs{1} < 0.00 * max(cropped_data_imgs{1}(:))) = 0;
imshow(cropped_data_imgs{1},[]); colormap hot

% Here, it will put the reconstructed elemental image to a 401 x 401
% canvas, matching the size of the 3D PSF. If you want to make it smaller
% or larger, please adjust the PSF size as well. Otherwise, it will
% generate artifacts. 

%% left
left_rank = EstimatedRanks.left;
best_rank.left = left_rank;
M_left = cell(left_rank, 1);
H_left = NMFcell_element_left{left_rank,1};
figure;
for kk = 1:left_rank
    tempFP = reshape(H_left(kk, :), xpixel/2, ypixel/2);
    tempFP = padarray(tempFP, [xpixel/4, ypixel/4], 0);
    M_left{kk} = tempFP;
    subplot(ceil(sqrt(left_rank)), ceil(sqrt(left_rank)), kk);
    imshow(M_left{kk}, []); colormap hot; title(['FingerPrint\_#', num2str(kk)]);
end

O_left = cell(left_rank, 1);
recon_image = zeros(xpixel, ypixel, left_rank);
Maximum_intensity = zeros(left_rank,left_rank);
xx = zeros(left_rank,left_rank);
yy = zeros(left_rank,left_rank);
noise_lvl = 1;

for k = 1:left_rank
    PSF = M_left{k};
    for i = 1:left_rank
        recon_image(:,:,i) = deconvwnr(M_left{i}, PSF, noise_lvl);
        threshold_intensity = max(recon_image(:,:,i), [], 'all') * 0.5;
        binary_mask = recon_image(:,:,i) > threshold_intensity;
        recon_image(:,:,i) = recon_image(:,:,i) .* binary_mask;
        [xx_temp, yy_temp] = find(recon_image(:,:,i) == max(recon_image(:,:,i), [], 'all'));
        if numel(xx_temp) > 1 || numel(yy_temp) > 1
            xx(i,k) = NaN;
            yy(i,k) = NaN;
        else
            xx(i,k) = floor(mean(xx_temp));
            yy(i,k) = floor(mean(yy_temp));
        end
        Maximum_intensity(i,k) = max(recon_image(:,:,i), [], 'all');
    end
    O_left{k} = sum(recon_image, 3);
end

figure;
for jj = 1:left_rank
    subplot(ceil(sqrt(left_rank)), ceil(sqrt(left_rank)), jj);
    imshow(O_left{jj}, []); colormap hot; title(['left_O\_#', num2str(jj)]);
end
%% stich left
Size = 1000;
First_pattern = 8;
[Reached_Pattern, Global_image_left, SNormlized_Maximum_intensity, num] = mergeimages(Maximum_intensity, O_left, left_rank, xx, yy, xpixel, ypixel, First_pattern, Size);
[Reached_Pattern, Global_image_left, SNormlized_Maximum_intensity, num] = mergeimages(Maximum_intensity, O_left, left_rank, xx, yy, xpixel, ypixel, First_pattern, Size);
figure;
imshow(Global_image_left(Size/2+(-Size/4:Size/4), Size/2+(-Size/4:Size/4)), []); colormap hot
title('Global image left');
cropped_data_imgs{2} = Global_image_left(Size/2+(-200:200), Size/2+(-200:200));
cropped_data_imgs{2}(cropped_data_imgs{2} < 0.00 * max(cropped_data_imgs{2}(:))) = 0;
imshow(cropped_data_imgs{2},[]); colormap hot
% [zleft] = BlindestimationMove(cropped_GT_top,cropped_data_imgs{1});
% figure;
% subplot 121
% imshow(zleft,[]);colormap hot
% subplot 122
% imshow(cropped_data_imgs{2},[]);colormap hot

%% center
center_rank = EstimatedRanks.center;
M_center = cell(center_rank, 1);
H_center = NMFcell_element_center{center_rank,1};
figure;
for kk = 1:center_rank
    tempFP = reshape(H_center(kk, :), xpixel/2, ypixel/2);
    tempFP = padarray(tempFP, [xpixel/4, ypixel/4], 0);
    M_center{kk} = tempFP;
    subplot(ceil(sqrt(center_rank)), ceil(sqrt(center_rank)), kk);
    imshow(M_center{kk}, []); colormap hot; title(['FingerPrint\_#', num2str(kk)]);
end


O_center = cell(center_rank, 1);
recon_image = zeros(xpixel, ypixel, center_rank);
Maximum_intensity = zeros(center_rank,center_rank);
xx = zeros(center_rank,center_rank);
yy = zeros(center_rank,center_rank);
noise_lvl = 1;

for k = 1:center_rank
    PSF = M_center{k};
    for i = 1:center_rank
        recon_image(:,:,i) = deconvwnr(M_center{i}, PSF, noise_lvl);
        threshold_intensity = max(recon_image(:,:,i), [], 'all') * 0.5;
        binary_mask = recon_image(:,:,i) > threshold_intensity;
        recon_image(:,:,i) = recon_image(:,:,i) .* binary_mask;
        [xx_temp, yy_temp] = find(recon_image(:,:,i) == max(recon_image(:,:,i), [], 'all'));
        if numel(xx_temp) > 1 || numel(yy_temp) > 1
            xx(i,k) = NaN;
            yy(i,k) = NaN;
        else
            xx(i,k) = floor(mean(xx_temp));
            yy(i,k) = floor(mean(yy_temp));
        end
        Maximum_intensity(i,k) = max(recon_image(:,:,i), [], 'all');
    end
    O_center{k} = sum(recon_image, 3);
end

figure;
for jj = 1:center_rank
    subplot(ceil(sqrt(center_rank)), ceil(sqrt(center_rank)), jj);
    imshow(O_center{jj}, []); colormap hot; title(['Center O\_#', num2str(jj)]);
end
%% stich center
Size = 1000;
First_pattern = 3;
[Reached_Pattern, Global_image_center, SNormlized_Maximum_intensity, num] = mergeimages(Maximum_intensity, O_center, center_rank, xx, yy, xpixel, ypixel, First_pattern, Size);
[Reached_Pattern, Global_image_center, SNormlized_Maximum_intensity, num] = mergeimages(Maximum_intensity, O_center, center_rank, xx, yy, xpixel, ypixel, First_pattern, Size);
figure;
imshow(Global_image_center(Size/2+(-Size/4:Size/4), Size/2+(-Size/4:Size/4)), []); colormap hot
title('Global image center');
cropped_data_imgs{3} = Global_image_center(Size/2+(-200:200), Size/2+(-200:200));
cropped_data_imgs{3}(cropped_data_imgs{3} < 0.00 * max(cropped_data_imgs{3}(:))) = 0;
imshow(cropped_data_imgs{3},[]); colormap hot
%% right
right_rank = EstimatedRanks.right;
best_rank.right = right_rank;
M_right = cell(right_rank, 1);
H_right = NMFcell_element_right{right_rank,1};
figure;
for kk = 1:right_rank
    tempFP = reshape(H_right(kk, :), xpixel/2, ypixel/2);
    tempFP = padarray(tempFP, [xpixel/4, ypixel/4], 0);
    M_right{kk} = tempFP;
    subplot(ceil(sqrt(right_rank)), ceil(sqrt(right_rank)), kk);
    imshow(M_right{kk}, []); colormap hot; title(['FingerPrint\_#', num2str(kk)]);
end

O_right = cell(right_rank, 1);
recon_image = zeros(xpixel, ypixel, right_rank);
Maximum_intensity = zeros(right_rank,right_rank);
xx = zeros(right_rank,right_rank);
yy = zeros(right_rank,right_rank);
noise_lvl = 1;

for k = 1:right_rank
    PSF = M_right{k};
    for i = 1:right_rank
        recon_image(:,:,i) = deconvwnr(M_right{i}, PSF, noise_lvl);
        threshold_intensity = max(recon_image(:,:,i), [], 'all') * 0.5;
        binary_mask = recon_image(:,:,i) > threshold_intensity;
        recon_image(:,:,i) = recon_image(:,:,i) .* binary_mask;
        [xx_temp, yy_temp] = find(recon_image(:,:,i) == max(recon_image(:,:,i), [], 'all'));
        if numel(xx_temp) > 1 || numel(yy_temp) > 1
            xx(i,k) = NaN;
            yy(i,k) = NaN;
        else
            xx(i,k) = floor(mean(xx_temp));
            yy(i,k) = floor(mean(yy_temp));
        end
        Maximum_intensity(i,k) = max(recon_image(:,:,i), [], 'all');
    end
    O_right{k} = sum(recon_image, 3);
end

figure;
for jj = 1:right_rank
    subplot(ceil(sqrt(right_rank)), ceil(sqrt(right_rank)), jj);
    imshow(O_right{jj}, []); colormap hot; title(['Right O\_#', num2str(jj)]);
end
%% stich right

Size = 1000;
First_pattern = 5;
[Reached_Pattern, Global_image_right, SNormlized_Maximum_intensity, num] = mergeimages(Maximum_intensity, O_right, right_rank, xx, yy, xpixel, ypixel, First_pattern, Size);
[Reached_Pattern, Global_image_right, SNormlized_Maximum_intensity, num] = mergeimages(Maximum_intensity, O_right, right_rank, xx, yy, xpixel, ypixel, First_pattern, Size);
figure;
imshow(Global_image_right(Size/2+(-Size/4:Size/4), Size/2+(-Size/4:Size/4)), []); colormap hot
title('Global image right');
cropped_data_imgs{4} = Global_image_right(Size/2+(-200:200), Size/2+(-200:200));
cropped_data_imgs{4}(cropped_data_imgs{4} < 0.00 * max(cropped_data_imgs{4}(:))) = 0;
figure;
imshow(cropped_data_imgs{4},[]); colormap hot
%% bottom
bottom_rank = EstimatedRanks.bottom;
best_rank.bottom = bottom_rank;
M_bottom = cell(bottom_rank, 1);
H_bottom = NMFcell_element_bottom{bottom_rank,1};
figure;
for kk = 1:bottom_rank
    tempFP = reshape(H_bottom(kk, :), xpixel/2, ypixel/2);
    tempFP = padarray(tempFP, [xpixel/4, ypixel/4], 0);
    M_bottom{kk} = tempFP;
    subplot(ceil(sqrt(bottom_rank)), ceil(sqrt(bottom_rank)), kk);
    imshow(M_bottom{kk}, []); colormap hot; title(['FingerPrint\_#', num2str(kk)]);
end

O_bottom = cell(bottom_rank, 1);
recon_image = zeros(xpixel, ypixel, bottom_rank);
Maximum_intensity = zeros(bottom_rank,bottom_rank);
xx = zeros(bottom_rank,bottom_rank);
yy = zeros(bottom_rank,bottom_rank);
noise_lvl = 1;

for k = 1:bottom_rank
    PSF = M_bottom{k};
    for i = 1:bottom_rank
        recon_image(:,:,i) = deconvwnr(M_bottom{i}, PSF, noise_lvl);
        threshold_intensity = max(recon_image(:,:,i), [], 'all') * 0.5;
        binary_mask = recon_image(:,:,i) > threshold_intensity;
        recon_image(:,:,i) = recon_image(:,:,i) .* binary_mask;
        [xx_temp, yy_temp] = find(recon_image(:,:,i) == max(recon_image(:,:,i), [], 'all'));
        if numel(xx_temp) > 1 || numel(yy_temp) > 1
            xx(i,k) = NaN;
            yy(i,k) = NaN;
        else
            xx(i,k) = floor(mean(xx_temp));
            yy(i,k) = floor(mean(yy_temp));
        end
        Maximum_intensity(i,k) = max(recon_image(:,:,i), [], 'all');
    end
    O_bottom{k} = sum(recon_image, 3);
end

figure;
for jj = 1:bottom_rank
    subplot(ceil(sqrt(bottom_rank)), ceil(sqrt(bottom_rank)), jj);
    imshow(O_bottom{jj}, []); colormap hot; title(['Bot O\_#', num2str(jj)]);
end
%% stich bottom
Size = 1000;
First_pattern = 8;
[Reached_Pattern, Global_image_bottom, SNormlized_Maximum_intensity, num] = mergeimages(Maximum_intensity, O_bottom, bottom_rank, xx, yy, xpixel, ypixel, First_pattern, Size);
[Reached_Pattern, Global_image_bottom, SNormlized_Maximum_intensity, num] = mergeimages(Maximum_intensity, O_bottom, bottom_rank, xx, yy, xpixel, ypixel, First_pattern, Size);
figure;
imshow(Global_image_bottom(Size/2+(-Size/4:Size/4), Size/2+(-Size/4:Size/4)), []); colormap hot
title('Global image bottom');

cropped_data_imgs{5} = Global_image_bottom(Size/2+(-200:200), Size/2+(-200:200));
cropped_data_imgs{5}(cropped_data_imgs{5} < 0.00 * max(cropped_data_imgs{5}(:))) = 0;
figure; imshow(cropped_data_imgs{5},[]); colormap hot
%% saving the recon. elemental images
save_folder = fullfile(path_img, 'Processed_0');
if ~exist(save_folder, 'dir')
    mkdir(save_folder);
end
tif_file = fullfile(save_folder, 'Recovered Elemental Image.tif');

for z = 1:5
    if z == 1
        temp = rescale(cropped_data_imgs{z});
        temp = im2uint16(temp);
        imwrite(temp, tif_file, 'tif', 'Compression', 'none');
    else
        temp = rescale(cropped_data_imgs{z});
        temp = im2uint16(temp);
        imwrite(temp, tif_file, 'tif', 'WriteMode', 'append', 'Compression', 'none');
    end
    disp(z)
end

% the noise could affect the 3D recon quality
% you can adjust the contrast to remove the noise if needed
% make sure you use the contrast-adjusted image for the following step if
% you make any changes


%% load and crop PSF
% PSF is provided to repeat the result in our study
path.PSF  = 'D:\GaTech Dropbox\Gao Zijun\Jia Lab\My paper\3D RNP';
lambda = 610; % 510 / 610 nm
PSF_load = [path.PSF,'\FLF_PSF_401_',num2str(lambda),'nm.mat'];
load(PSF_load);
% crop out elemental image and corresponding PSF
elementImage_size = 401;
Image_size = [elementImage_size,elementImage_size];
num_cols = 3;
indices_to_crop = [2, 4, 5, 6, 8];
cropped_psf       = cell(1, numel(indices_to_crop));
for k = 1:numel(indices_to_crop)
    idx = indices_to_crop(k);
    row = ceil(idx / num_cols);
    col = mod(idx-1, num_cols) + 1;
    x_start = (col-1) * elementImage_size + 1;
    y_start = (row-1) * elementImage_size + 1;
    cropped_psf{k}       = FLF_HyRPSF_Nor(y_start:y_start+elementImage_size-1, x_start:x_start+elementImage_size-1, :);
end

disp('PSF cropped');
disp('---calculating OTF---')
% get OTF
OTF_store    = cell(1, numel(indices_to_crop));
OTFInV_store = cell(1, numel(indices_to_crop));
Magnify_val = 65535;
for o = 1:5 % calculate the OTF
    [FLFPSF_75_OTFun1_temp, FLFPSF_75tOTFun1_temp] = getOTFWH( single( cropped_psf{o} ) );gpuDevice;
    OTF_N_data_temp  = gpuArray(single( Magnify_val.* FLFPSF_75_OTFun1_temp));
    OTF_store{o}     = OTF_N_data_temp;
    OTF_T_data_temp  = gpuArray(single( Magnify_val.* FLFPSF_75tOTFun1_temp));
    OTFInV_store{o}  = OTF_T_data_temp;
end
disp('OTF obtained')

%% patch-wised deconvolution with alignment
% initialization
clear Recon_data
close all
clear itr
ref = 3;

[FFTPad_Tep,Recon_data] = FLFM_RecImageSetting(cropped_data_imgs{ref}, OTF_store{ref},OTFInV_store{ref});

for ini_itr = 1:2 % initialize the volume
    idx = ref;
    OTFtemp = OTF_store{1, idx};      % FProj
    OTFinvtemp = OTFInV_store{1, idx}; % BProj
    patchtemp = single(cropped_data_imgs{1, idx}); % patch
    [Recon_proj] = FProj(Image_size, FFTPad_Tep, OTFtemp, Recon_data);
    [Recon_data] = BProj(Image_size, FFTPad_Tep, OTFinvtemp, Recon_data, patchtemp, Recon_proj);
    Recon_data(isnan(Recon_data)) = 0;
    U65_Imshow_B16_MIP_3D_Fire(Recon_data);
    disp(ini_itr)
end

% loop other elemental images

tic;

abandon = 6; % drop a low-rnp recon elemental images, 1-5 means drop one view, 6 means no drop
for i = 1:7
    % itr for R-L deconv, 10 is commonly used in this work. Over-Dec
    % could lead to disappear of dark objects 6 and 11 are recommendded
    % picking the number of itr is the key for reconstruction result make
    % sure the itr ends on the elemental image with the best quality In
    % extreme case, for example, elemental image 4 and 5 are not
    % well-reconstructed, itr number smaller than 5 is also acceptable, but
    % will have slightly lower resolution
    idx = mod(i-1, 5) + 1;  % ensures idx is 1 to 5
    if idx == abandon
        continue

    else
        OTFtemp = OTF_store{1, idx};      % FProj
        OTFinvtemp = OTFInV_store{1, idx}; % BProj
        patchtemp = single(cropped_data_imgs{1, idx}); % patch
        [Recon_proj] = FProj(Image_size, FFTPad_Tep, OTFtemp, Recon_data);
        [aligned_image] = BlindestimationMove(patchtemp, gather(Recon_proj));
        %     align_image_store{i} = aligned_image + randi([50, 100], elementImage_size,elementImage_size);
        align_image_store{i} = aligned_image;
        aligned_image(aligned_image<0) = 0;
        aligned_image = rescale(aligned_image);
        [Recon_data] = BProj(Image_size, FFTPad_Tep, OTFinvtemp, Recon_data, aligned_image, Recon_proj);
        Recon_data(isnan(Recon_data)) = 0;
        Recon_data(Recon_data<0) = 0;
        U65_Imshow_B16_MIP_3D_Fire(Recon_data);title(['i = ', num2str(i)]);
        itr(1,i) = i;
    end
    % disp(i)
end
toc;
% close all

Recon_data = P35_Imgcrop_centerS(gather(Recon_data),201);
U65_Imshow_B16_MIP_3D_Fire(Recon_data);
%% save the final output
mat_file1 = fullfile(save_folder, ['Recon_3D_volume' '.mat']);
mat_file2 = fullfile(save_folder, ['dec_itr'         '.mat']);
mat_file3 = fullfile(save_folder, ['ref_ele'         '.mat']);
tif_file = fullfile(save_folder,  [img_name        '_Recon_3D.tif']);

Recon_data_uint16 = rescale(Recon_data);
Recon_data_uint16 = im2uint16(Recon_data_uint16);
for z = 1:size(Recon_data_uint16, 3)
    if z == 1
        imwrite(Recon_data_uint16(:,:,z), tif_file, 'tif', 'Compression', 'none');
    else
        imwrite(Recon_data_uint16(:,:,z), tif_file, 'tif', 'WriteMode', 'append', 'Compression', 'none');
    end
end
save(mat_file1, 'Recon_data_uint16');
U65_Imshow_B16_MIP_3D_Fire(Recon_data);
imwrite(ans, fullfile(save_folder, 'MAX_Proj_FLFM_Blind_Recon_RNP.png'), 'png');
save(mat_file2, 'itr');
save(mat_file3, 'ref');

close all
%%  save the GT Recon

GT_elemental = zeros(401,401,5);

GT_elemental(:,:,1) = cropped_GT_top;
GT_elemental(:,:,2) = cropped_GT_left;
GT_elemental(:,:,3) = cropped_GT_center;
GT_elemental(:,:,4) = cropped_GT_right;
GT_elemental(:,:,5) = cropped_GT_bottom;

clear Recon_data2
ref = 1;
[FFTPad_Tep,Recon_data2] = FLFM_RecImageSetting(GT_elemental(:,:,ref), OTF_store{ref},OTFInV_store{ref});

U65_Imshow_B16_MIP_3D_Fire(Recon_data2);
tic;
for i = 1:10
    idx = mod(i-1, 5) + 1;  % ensures idx is 1 to 5   
    OTFtemp = OTF_store{1, idx};      % FProj
    OTFinvtemp = OTFInV_store{1, idx}; % BProj
    patchtemp = single(GT_elemental(:,:,idx)); % patch
    [Recon_proj] = FProj(Image_size, FFTPad_Tep, OTFtemp, Recon_data2);
    [Recon_data2] = BProj(Image_size, FFTPad_Tep, OTFinvtemp, Recon_data2, patchtemp, Recon_proj);
    Recon_data2(isnan(Recon_data2)) = 0;
    U65_Imshow_B16_MIP_3D_Fire(Recon_data2);
    disp(i)
end
toc;
close all

Recon_data2 = P35_Imgcrop_centerS(gather(Recon_data2),301);
U65_Imshow_B16_MIP_3D_Fire(Recon_data2);


GT_tif_file = fullfile(path_img,  ['GT_Recon_3D.tif']);

Recon_data_uint16_2 = rescale(Recon_data2);
Recon_data_uint16_2 = im2uint16(Recon_data_uint16_2);
for z = 1:size(Recon_data_uint16_2, 3)
    if z == 1
        imwrite(Recon_data_uint16_2(:,:,z), GT_tif_file, 'tif', 'Compression', 'none');
    else
        imwrite(Recon_data_uint16_2(:,:,z), GT_tif_file, 'tif', 'WriteMode', 'append', 'Compression', 'none');
    end
end
imwrite(ans, fullfile(path_img, 'MAX_Proj_GT.png'), 'png');