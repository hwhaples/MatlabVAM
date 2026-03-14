%% example_material_aware.m
% Demonstrates material-aware tomographic reconstruction via Beer's Law.
% Compare standard iradon against Beer's law attenuation and kinetic conversion.

%% Set up pathing
% Robust path setup for example script
scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(fileparts(scriptDir));

addpath(fullfile(projectRoot, 'src'));
addpath(fullfile(projectRoot, 'src', 'kinetics'));
addpath(fullfile(projectRoot, 'src', 'optics'));
addpath(fullfile(projectRoot, 'src', 'optimizers'));

%% 1. Common Parameters
targetPath = fullfile(projectRoot, 'static', 'mit_logo.png');
target = im2double(imcomplement(rgb2gray(imread(targetPath))));
target = target > 0.5; % Binarize

% Geometry
image_size = size(target, 1);
vial_radius_px = floor(image_size / 2) - 5;
num_angles = 360;
theta = linspace(0, 360, num_angles + 1); theta(end) = [];

% Material & Kinetics
k_model = TuKineticModel();
p = k_model.default_params();  % setting default parameters
alpha_crit = 0.3; % Structural threshold

% Physical dimensions
vial_diameter_cm = 2.0;
vial_diameter_px = 2 * vial_radius_px;

% Attenuation from 1/cm to 1/pixel
mu_physical = 0.0;
mu_px = mu_physical_to_pixel(mu_physical, vial_diameter_cm, vial_diameter_px);

% Target Intensity for calculating exposure time
% We will aim for a peak intensity of 15 mW/cm2 in the center
I_target = 0.5;
t_exp = k_model.solve_time_to_alpha(alpha_crit, I_target, p);
t_exp = t_exp * 3;
fprintf('Calculated exposure time: %.2f seconds for target alpha=%.2f at I=%.1f\n', t_exp, alpha_crit, I_target);

%% 2. Part 1: Standalone Reconstruction Comparison
% Generate sinogram from perfect target
fprintf('Generating sinogram via radon...\n');
sinogram = radon(target, theta);

% A. Standard iradon (Uniform medium)
fprintf('Reconstructing with iradon...\n');
dose_iradon = iradon(sinogram, theta, 'linear', 'none', 1, image_size);
dose_iradon = dose_iradon / max(dose_iradon(:)); % Normalize

% B. Beer's Law Forward Projection
fprintf('Reconstructing with Beer''s Law (mu=%.3f)...\n', mu_px);
[dose_beers, vial_mask] = reconstruct_dose_beers_law(sinogram, theta, mu_px, vial_radius_px, image_size);
dose_beers = dose_beers / max(dose_beers(:)); % Normalize

% C. Evaluate Conversion & Cure Height (using sequential Beer's law dose sequence)
fprintf('Evaluating sequential kinetics and cure depth...\n');
% Compute the full 3D spatiotemporal stack
[I_stack, ~, ~] = evaluate_dose_stack(sinogram, theta, mu_px, vial_radius_px, image_size);

% Must re-normalize the slice sequence corresponding to target physical intensities
max_I = max(I_stack(:));
if max_I > 0
    I_stack = (I_stack ./ max_I) .* I_target;
end

% Sequential Time Step
dt = t_exp / num_angles;

conversion_map = k_model.evaluate_sequential(I_stack, dt, p);

% Evaluate cure height (z into the screen) for each pixel
max_depth_px = 100;
num_z_pts = 200;
z = linspace(0, max_depth_px, num_z_pts)';

cure_map = zeros(image_size, image_size);

% for c = 1:image_size
%     for r = 1:image_size
%         pixel_I_seq = squeeze(I_stack(r, c, :));
%         if all(pixel_I_seq == 0)
%             cure_map(r, c) = 0;
%             continue;
%         end
% 
%         % 1D Attenuation
%         I_z_seqs = reshape(pixel_I_seq, 1, 1, num_angles) .* reshape(exp(-mu_px * z), num_z_pts, 1, 1);
% 
%         % Evaluate kinetics sequentially
%         alpha_z = squeeze(k_model.evaluate_sequential(I_z_seqs, dt, p));
% 
%         % Find threshold crossing
% 
%         cure_map(r, c) = estimate_cure_height(z, alpha_z, alpha_crit);
%     end
% end

%% 3. Part 2: Integrated Material-Aware Optimizer
fprintf('\n--- Running Optimizers ---\n');
iters = 50;

% Baseline OSMO
fprintf('Running OSMOOptimizer (baseline)...\n');
opt_osmo = OSMOOptimizer(target, num_angles, iters, calculate_metrics=true);
opt_osmo.run_optimization();

% Material Aware
fprintf('Running MaterialAwareOptimizer...\n');
opt_mat = MaterialAwareOptimizer(target, num_angles, iters, mu_px, vial_radius_px, ...
    k_model, t_exp, alpha_crit, target_peak_intensity=I_target, calculate_metrics=true);
opt_mat.run_optimization();

% Calculate advanced metrics from MaterialAware results
mat_conversion = opt_mat.evaluate_conversion(I_target);  % FIX BUG IN HOW YOU GET CONVERSION
mat_conversion = opt_mat.final_dose;
% mat_cure = opt_mat.evaluate_cure_height(max_depth_px, num_z_pts, I_target);

%% 4. Visualization
fprintf('Plotting results...\n');
figure('Name', 'Standalone Reconstruction vs Beer''s Law', 'Position', [100 100 1200 800]);

subplot(2, 3, 1);
imagesc(target); title('Target'); axis image off; colormap(parula);

subplot(2, 3, 2);
imagesc(dose_iradon); title('iradon Dose'); axis image off; colorbar;

subplot(2, 3, 3);
imagesc(dose_beers); title(sprintf('Beer''s Law Dose (mu=%.1f/cm)', mu_physical)); axis image off; colorbar;

subplot(2, 3, 4);
imagesc(conversion_map); title('Fractional Conversion (\alpha)');
axis image off; colorbar;
max_conv = max(1e-6, max(conversion_map(:)));
clim([0 max_conv]);

subplot(2, 3, 5);
imagesc(conversion_map > alpha_crit); title('Thresholded on \alpha'); axis image off;

subplot(2, 3, 6);
% Show cure height heatmap
imagesc(cure_map);
axis image off; colorbar;
title('Cure Depth (pixels)');

% Optimizer comparison figure
figure('Name', 'Optimizer Comparison: OSMO vs Material-Aware', 'Position', [150 150 1000 700]);
subplot(2, 2, 1);
imagesc(opt_osmo.final_dose); title('OSMO Final Dose'); axis image off; colorbar;

subplot(2, 2, 2);
imagesc(opt_osmo.final_result); title('OSMO Binarized'); axis image off;

subplot(2, 2, 3);
imagesc(opt_mat.final_dose); title('Material-Aware Final Dose'); axis image off; colorbar;

subplot(2, 2, 4);
imagesc(mat_conversion > alpha_crit); title('Material-Aware (Thresholded on \alpha)'); axis image off;

fprintf('Done exploring material-aware reconstruction.\n');
