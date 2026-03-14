%% example_single_angle_projection.m
% Visualizes a pattern being projected from a selected angle,
% showing the intensity map with absorbance decay in the vial.

%% Set up pathing
scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(fileparts(scriptDir));

addpath(fullfile(projectRoot, 'src'));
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
vial_diameter_cm = 2;
vial_diameter_px = 2 * vial_radius_px;

% Set a sufficiently high attenuation to clearly see the decay (e.g. 1.5 1/cm)
mu_physical = 0.5;
mu_px = mu_physical_to_pixel(mu_physical, vial_diameter_cm, vial_diameter_px);

%% Generate Projection Data
fprintf('Generating sinogram...\n');
sinogram = radon(target, theta);
sinogram_clipped = max(0, sinogram);

%% Select an Angle to Visualize
angle_idx = 1; % Index 91 corresponds to exactly 90 degrees
selected_angle = theta(angle_idx);
fprintf('Visualizing projection at %.1f degrees...\n', selected_angle);

%% Calculate Intensity Field
fprintf('Calculating intensity field with Beer''s Law...\n');
% We can use evaluate_dose_stack to get the 3D matrix of all spatial intensities
[I_stack, dose_map, vial_mask] = evaluate_dose_stack(sinogram_clipped, theta, mu_px, vial_radius_px, image_size);

% Extract the intensity field for the selected angle
I_slice = I_stack(:, :, angle_idx);

%% Visualization
figure('Name', sprintf('Single Angle Projection (%.1f deg, mu=%.1f/cm)', selected_angle, mu_physical), 'Position', [100 100 1200 400]);

% 1. Target Image
subplot(1, 4, 1);
imagesc(target);
title('Target Image');
axis image off;
colormap(gca, parula);

% 2. 1D Projection profile from the sensor
subplot(1, 4, 2);
plot(sinogram_clipped(:, angle_idx), 'LineWidth', 2);
title(sprintf('1D Projection Profile\nAngle: %.1f deg', selected_angle));
xlabel('Sensor Bin');
ylabel('Intensity');
grid on;

% 3. 2D Intensity Field in the Vial (Absorbance Decay)
subplot(1, 4, 3);
imagesc(I_slice);
title(sprintf('Intensity Field in Vial\n(Beer''s Law, \\mu=%.1f/cm)', mu_physical));
axis image off;
colorbar;
colormap(gca, hot);

% Draw vial boundary for context
hold on;
th = linspace(0, 2*pi, 100);
cx = floor((image_size + 1)/2);
cy = floor((image_size + 1)/2);
plot(cx + vial_radius_px*cos(th), cy + vial_radius_px*sin(th), 'w--', 'LineWidth', 1);
hold off;

% 4. Cumulative dose map
subplot(1, 4, 4);
imagesc(dose_map);
title('Cumulative Dose Map');
axis image off;
colorbar;
colormap(gca, hot);

fprintf('Visualization complete.\n');
