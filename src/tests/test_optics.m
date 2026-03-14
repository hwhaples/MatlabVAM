%% test_optics.m — Smoke tests for the optics module.
%
%   Tests:
%     1. intensity_model_1D — correct Beer-Lambert values
%     2. estimate_cure_height — threshold interpolation and edge cases
%     3. linear_optics_model_1D — E = I * t
%     4. calc_working_curve_jacobs — monotonic cure depth, correct size
%
%   Run from the project root:
%       addpath(genpath('src'));
%       test_optics

%% Robust path setup
scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(fileparts(scriptDir));

addpath(fullfile(projectRoot, 'src'));
addpath(fullfile(projectRoot, 'src', 'kinetics'));
addpath(fullfile(projectRoot, 'src', 'optics'));
addpath(fullfile(projectRoot, 'src', 'utils'));

fprintf('\n======== Optics Module Tests ========\n\n');

%% 1. intensity_model_1D — Beer-Lambert
I0 = 100;
mu = 2.0;
depth_max = 3.0;
N = 1000;

[I_z, z] = intensity_model_1D(I0, mu, depth_max, N);

% Size check
assert(numel(I_z) == N, 'I_z length must equal N.');
assert(numel(z) == N, 'z length must equal N.');
fprintf('[PASS] intensity_model_1D: output sizes correct.\n');

% Value at z=0 should be I0
assert(abs(I_z(1) - I0) < 1e-10, 'I_z(0) must equal I0.');
fprintf('[PASS] intensity_model_1D: I_z(0) == I0.\n');

% At z = 1/mu (penetration depth), I should be I0*exp(-1)
pen_depth = 1 / mu;
[~, pen_idx] = min(abs(z - pen_depth));
expected_I = I0 * exp(-1);
assert(abs(I_z(pen_idx) - expected_I) < 0.5, ...
    'I_z at penetration depth should be approximately I0*exp(-1).');
fprintf('[PASS] intensity_model_1D: correct value at penetration depth.\n');

% Monotonically decreasing
assert(all(diff(I_z) <= 0), 'Intensity must be non-increasing with depth.');
fprintf('[PASS] intensity_model_1D: monotonically non-increasing.\n');

%% 2. estimate_cure_height
z_test = linspace(0, 2, 500);

% Case: decaying profile with known crossing
profile_decay = exp(-2.5 * z_test);
h1 = estimate_cure_height(z_test, profile_decay, 0.1);
assert(h1 > 0 && h1 < 2, 'Cure height should be between 0 and depth_max.');
% Verify: at h1, profile should be approximately 0.1
expected_val = exp(-2.5 * h1);
assert(abs(expected_val - 0.1) < 0.01, 'Interpolation should be accurate.');
fprintf('[PASS] estimate_cure_height: correct interpolated depth.\n');

% Edge case: profile always below threshold -> h = 0
profile_low = 0.01 * ones(size(z_test));
h_low = estimate_cure_height(z_test, profile_low, 0.1);
assert(h_low == 0, 'Should return 0 when profile never reaches threshold.');
fprintf('[PASS] estimate_cure_height: all-below-threshold returns 0.\n');

% Edge case: profile always above threshold -> h = max(z)
profile_high = 10 * ones(size(z_test));
h_high = estimate_cure_height(z_test, profile_high, 0.1);
assert(h_high == max(z_test), 'Should return max(z) when profile always exceeds threshold.');
fprintf('[PASS] estimate_cure_height: all-above-threshold returns max(z).\n');

%% 3. linear_optics_model_1D
t_exp = 5;
E_z = linear_optics_model_1D(I_z, t_exp);

assert(numel(E_z) == N, 'E_z length must match I_z.');
fprintf('[PASS] linear_optics_model_1D: correct output size.\n');

% E(0) should be I0 * t_exp
assert(abs(E_z(1) - I0 * t_exp) < 1e-10, 'E_z(0) must equal I0 * t_exp.');
fprintf('[PASS] linear_optics_model_1D: E_z(0) == I0 * t_exp.\n');

% Check element-wise relationship
assert(all(abs(E_z - I_z * t_exp) < 1e-10), 'E_z must equal I_z * t_exp element-wise.');
fprintf('[PASS] linear_optics_model_1D: E = I * t verified element-wise.\n');

%% 4. calc_working_curve_jacobs
model = TuKineticModel();
p = model.default_params();

t_wc = linspace(0, 20, 50);
alpha_crit = 0.4;
I0_wc = 100;
mu_wc = 2.5;

[h_cure, e_vec, t_out] = calc_working_curve_jacobs( ...
    I0_wc, mu_wc, 2.0, 500, t_wc, alpha_crit, p);

% Size checks
assert(numel(h_cure) == numel(t_wc), 'h_cure size must match t_vec.');
assert(numel(e_vec) == numel(t_wc), 'e_vec size must match t_vec.');
fprintf('[PASS] calc_working_curve_jacobs: correct output sizes.\n');

% All cure heights should be non-negative
assert(all(h_cure >= 0), 'Cure heights must be >= 0.');
fprintf('[PASS] calc_working_curve_jacobs: all h_cure >= 0.\n');

% Cure depth should be non-decreasing with time
assert(issorted(h_cure), 'Cure depth must be non-decreasing with increasing time.');
fprintf('[PASS] calc_working_curve_jacobs: cure depth is non-decreasing.\n');

% Energy vector should match I0 * t_vec
assert(all(abs(e_vec - I0_wc * t_wc) < 1e-10), 'e_vec must equal I0 * t_vec.');
fprintf('[PASS] calc_working_curve_jacobs: e_vec == I0 * t_vec.\n');

% At t=0, cure depth should be 0
assert(h_cure(1) == 0, 'At t=0, cure height should be 0.');
fprintf('[PASS] calc_working_curve_jacobs: h_cure(t=0) == 0.\n');

%% Summary
fprintf('\n======== All optics tests PASSED ========\n\n');
