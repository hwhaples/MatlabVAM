%% example_single_angle_projection.m
% Visualizes a pattern being projected from a selected angle,
% showing the intensity map with absorbance decay in the vial.
clear; clf;
%% Set up pathing
scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(fileparts(scriptDir));

addpath(fullfile(projectRoot, 'src'));
addpath(fullfile(projectRoot, 'src', 'kinetics'));
addpath(fullfile(projectRoot, 'src', 'optics'));

%% Parameters
targetPath = fullfile(projectRoot, 'static', 'mit_logo.png');
target = im2double(imcomplement(rgb2gray(imread(targetPath))));
target = target > 0.5; % Binarize

image_size = size(target, 1);
vial_radius_px = floor(image_size / 2) - 5;

% Define angles
num_angles = 360;
theta = linspace(0, 360, num_angles + 1); theta(end) = [];

% Physical dimensions and attenuation
vial_diameter_cm = 2.0;
vial_diameter_px = 2 * vial_radius_px;

% Set a sufficiently high attenuation to clearly see the decay (e.g. 1.5 1/cm)
mu_physical = 0.5;
mu_px = mu_physical_to_pixel(mu_physical, vial_diameter_cm, vial_diameter_px);

%% Generate Projection Data
fprintf('Generating sinogram...\n');
sinogram = radon(target, theta);
sinogram_clipped = max(0, sinogram);

%% Select an Angle to Visualize (Removed from this script)
% We are now visualizing the sequential conversion kinetics across all angles.

%% Calculate Intensity Field
fprintf('Calculating full 3D intensity field with Beer''s Law...\n');
% We use evaluate_dose_stack to get the 3D matrix of all spatial intensities
[I_stack, dose_map, vial_mask] = evaluate_dose_stack(sinogram_clipped, theta, mu_px, vial_radius_px, image_size);

%% Set up Kinetic Model
k_model = TuKineticModel();
p = k_model.default_params();
alpha_crit = 0.3;

% Target Intensity for calculating exposure time
I_target = 0.5;
t_exp = k_model.solve_time_to_alpha(alpha_crit, I_target, p);
fprintf('Calculated target exposure time: %.2f seconds\n', t_exp);

% Re-normalize the slice sequence corresponding to target physical intensities
max_I = max(I_stack(:));
if max_I > 0
    I_stack = (I_stack ./ max_I) .* I_target;
end

% Sequential Time Step
dt = (t_exp * 3) / num_angles; %t_exp / num_angles;

fprintf('Simulating sequential kinetic conversion...\n');
[alpha_final, alpha_history] = k_model.evaluate_sequential(I_stack, dt, p);

%% Visualization: Interactive Slider GUI
fprintf('Launching interactive visualization...\n');

fig = figure('Name', 'Sequential Fractional Conversion', 'Position', [100 100 800 600]);

% Create axes for the image
ax = axes('Parent', fig, 'Position', [0.1, 0.2, 0.8, 0.7]);

% Prepare initial RGB image
max_alpha_val = max(alpha_history(:));
if max_alpha_val == 0, max_alpha_val = 1; end
initial_data = alpha_history(:, :, 1);
rgb_init = alpha_to_rgb(initial_data, alpha_crit, max_alpha_val);

h_img = image(ax, rgb_init);
axis(ax, 'image', 'off');
title(ax, sprintf('Fractional Conversion (Exposure 1 / %d)', num_angles));

% Note: Colorbar may not perfectly reflect the red override on RGB images
colormap(ax, parula);
cb = colorbar(ax);
cb.Label.String = 'Alpha (Parula color scale)';
clim(ax, [0, max_alpha_val]);

% Add vial boundary overlay
hold(ax, 'on');
th = linspace(0, 2*pi, 100);
cx = floor((image_size + 1)/2);
cy = floor((image_size + 1)/2);
plot(ax, cx + vial_radius_px*cos(th), cy + vial_radius_px*sin(th), 'w--', 'LineWidth', 1);
hold(ax, 'off');

% Create slider UI control
slider_handle = uicontrol('Parent', fig, 'Style', 'slider', ...
    'Position', [80, 50, 640, 20], ...
    'value', 1, 'min', 1, 'max', num_angles, ...
    'SliderStep', [1/(num_angles-1) 10/(num_angles-1)]);

% Create label
label_handle = uicontrol('Parent', fig, 'Style', 'text', ...
    'Position', [80, 20, 640, 20], ...
    'String', sprintf('Step 1: %.1f degrees, time = %.3fs', theta(1), dt), ...
    'FontSize', 10);

% Define callback function
update_display = @(es, ed) update_slice(es.Value, h_img, ax, label_handle, alpha_history, theta, dt, num_angles, alpha_crit, max_alpha_val);
set(slider_handle, 'Callback', update_display);

% Ensure smooth sliding
addlistener(slider_handle, 'ContinuousValueChange', update_display);

fprintf('Done. Move the slider to step through the exposures.\n');

%% Figure 2: 1D Kinetic Response (Constant Intensity)
fprintf('Generating 1D kinetic response plot...\n');
t_vec = linspace(0, 100, 500);%linspace(0, t_exp * 2, 500); % Show up to 2x exposure time
alpha_vec = k_model.evaluate(0.5, t_vec, p);

figure('Name', '1D Kinetic Response', 'Position', [920 100 600 400]);
plot(t_vec, alpha_vec, 'LineWidth', 2);
hold on;
yline(alpha_crit, 'r--', sprintf('alpha_crit = %.2f', alpha_crit), 'LineWidth', 1.5, 'LabelHorizontalAlignment', 'left');
xline(t_exp, 'k:', sprintf('t_exp = %.2fs', t_exp), 'LineWidth', 1.5);
hold off;

grid on;
xlabel('Time (s)');
ylabel('Fractional Conversion (\alpha)');
title(sprintf('Kinetic Response at I = %.0f mW/cm^2', I_target));
legend('Conversion Profile', 'Structural Threshold', 'Exposure Limit', 'Location', 'southeast');
ylim([0 p.alpha_u * 1.1]);

%% Helper Functions
function update_slice(val, h_img, ax, label_handle, hist_data, theta, dt, num_angles, alpha_crit, max_alpha_val)
idx = round(val);
data = hist_data(:, :, idx);

rgb = alpha_to_rgb(data, alpha_crit, max_alpha_val);
set(h_img, 'CData', rgb);

title(ax, sprintf('Fractional Conversion (Exposure %d / %d)', idx, num_angles));
set(label_handle, 'String', sprintf('Step %d: %.1f degrees, time = %.3fs', idx, theta(idx), idx * dt));
end

function rgb = alpha_to_rgb(data, alpha_crit, max_val)
% Map data to parula colormap
cmap = parula(256);
% Normalize data for colormap lookup
norm_data = data / max_val;
norm_data(norm_data > 1) = 1;
norm_data(norm_data < 0) = 0;

% Convert to RGB using ind2rgb
indices = floor(norm_data * 255) + 1;
rgb = ind2rgb(indices, cmap);

% Highlight values over alpha_crit in red
mask = data > alpha_crit;
r = rgb(:,:,1); g = rgb(:,:,2); b = rgb(:,:,3);
r(mask) = 1; g(mask) = 0; b(mask) = 0;
rgb = cat(3, r, g, b);
end
