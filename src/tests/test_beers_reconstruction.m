% test_beers_reconstruction.m
% Smoke tests for reconstruct_dose_beers_law
disp('Running test_beers_reconstruction...');

% Common parameters
image_size = 101;
vial_radius_px = 40;
theta = 0:1:179;

% Get natural number of detectors
dummy = zeros(image_size);
[~, xp] = radon(dummy, theta(1));
num_detectors = length(xp);
sinogram = ones(num_detectors, length(theta));

%% Test 1: Uniform sinogram -> symmetric dose
mu = 0.05;
theta_sym = 0:1:359;
sinogram_sym = ones(num_detectors, length(theta_sym));
[dose_map, vial_mask] = reconstruct_dose_beers_law(sinogram_sym, theta_sym, mu, vial_radius_px, image_size);

% Check symmetry (center row vs center col)
cx = floor((image_size+1)/2);
center_row = dose_map(cx, :);
center_col = dose_map(:, cx)';

diff_sym = max(abs(center_row - center_col));
assert(diff_sym < 1e-4, 'Test 1 Failed: Dose map is not radially symmetric');
disp('Test 1 Passed: Radially symmetric');

%% Test 2: mu = 0 should be similar to iradon (unattenuated)
mu_zero = 0;
[dose_zero, ~] = reconstruct_dose_beers_law(sinogram, theta, mu_zero, vial_radius_px, image_size);

% iradon for comparison (with no filtering to match our sum)
sino_clipped = max(0, sinogram);
dose_iradon = iradon(sino_clipped, theta, 'linear', 'none', 1, image_size);

% Correlation should be high
dose_zero_valid = dose_zero(vial_mask);
dose_iradon_valid = dose_iradon(vial_mask);
corr_matrix = corrcoef(dose_zero_valid, dose_iradon_valid);
assert(corr_matrix(1,2) > 0.99, 'Test 2 Failed: mu=0 does not correlate with iradon');
disp('Test 2 Passed: mu=0 matches iradon');

%% Test 3: Higher mu -> less dose at center
mu_high = 0.1;
[dose_high, ~] = reconstruct_dose_beers_law(sinogram, theta, mu_high, vial_radius_px, image_size);

assert(dose_high(cx, cx) < dose_map(cx, cx), 'Test 3 Failed: Higher mu did not reduce center dose');
disp('Test 3 Passed: Higher mu reduces center dose');

%% Test 4: Dose confined to vial mask
dose_outside = dose_map(~vial_mask);
assert(all(dose_outside == 0), 'Test 4 Failed: Dose found outside vial mask');
disp('Test 4 Passed: Dose confined to mask');

%% Test 5: Single angle attenuation profile
theta_single = 0; % rays travel along y'
sinogram_single = ones(num_detectors, 1);
[dose_single, ~] = reconstruct_dose_beers_law(sinogram_single, theta_single, mu, vial_radius_px, image_size);

% The ray passing through the center (x=0) travels along the y-axis.
% Since theta=0, x_prime = x, y_prime = y.
% Rays enter from y_prime = +R. So at x=0, distance traveled is R - y.
% Intensity should match exp(-mu * (R - y))
y_vals = (-vial_radius_px:vial_radius_px)';
expected_profile = exp(-mu * (vial_radius_px - y_vals)) * (pi / length(theta_single));

% In the grid, row index is cx - y, where cx = center.
actual_profile = zeros(size(y_vals));
for k = 1:length(y_vals)
    y_k = y_vals(k);
    row_idx = cx - y_k;
    actual_profile(k) = dose_single(row_idx, cx);
end

diff_profile = max(abs(expected_profile - actual_profile));
assert(diff_profile < 1e-4, 'Test 5 Failed: Single angle profile does not match Beer''s law');
disp('Test 5 Passed: Single angle matches analytical Beer''s law');

disp('All tests passed!');
