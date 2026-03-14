%% test_kinetic_model.m  — Smoke tests for the KineticModel / TuKineticModel hierarchy.
%
%   Run from the project root:
%       addpath(genpath('src'));
%       test_kinetic_model
%
%   All assertions print PASS/FAIL to the command window.

%% Set up pathing for example script
% Robust path setup for example script
scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(fileparts(scriptDir)); % parent/parent (src/examples -> root)

% Add src to path
addpath(fullfile(projectRoot, 'src'));
addpath(fullfile(projectRoot, 'src', 'kinetics'));
addpath(fullfile(projectRoot, 'src', 'utils'));



fprintf('\n======== KineticModel / TuKineticModel Tests ========\n\n');

%% 1. Instantiation & Inheritance
model = TuKineticModel();
assert(isa(model, 'KineticModel'), 'TuKineticModel must inherit from KineticModel.');
fprintf('[PASS] TuKineticModel is a KineticModel.\n');

assert(isa(model, 'handle'), 'KineticModel must be a handle class.');
fprintf('[PASS] KineticModel is a handle class.\n');

%% 2. param_names
names = model.param_names;
assert(iscell(names), 'param_names must be a cell array.');
assert(numel(names) == 5, 'Tu model should have 5 parameters.');
fprintf('[PASS] param_names has 5 entries: %s\n', strjoin(names, ', '));

%% 3. default_params
p = model.default_params();
for i = 1:numel(names)
    assert(isfield(p, names{i}), sprintf('default_params missing field: %s', names{i}));
end
fprintf('[PASS] default_params returns all expected fields.\n');

%% 4. Forward evaluation — basic shape & bounds
I = [5; 10; 20];
t = [0; 10; 30; 60; 120];

% Broadcast to a grid
[I_grid, t_grid] = meshgrid(I, t);
I_vec = I_grid(:);
t_vec = t_grid(:);

[alpha, t_eff] = model.evaluate(I_vec, t_vec, p);

assert(numel(alpha) == numel(I_vec), 'Output size must match input size.');
assert(all(alpha >= 0), 'Conversion must be >= 0.');
assert(all(alpha <= p.alpha_u + eps), 'Conversion must not exceed alpha_u.');
fprintf('[PASS] evaluate: correct shape and bounded [0, alpha_u].\n');

% Check monotonicity: higher time => higher conversion (for fixed I)
for ii = 1:numel(I)
    mask = I_vec == I(ii);
    a_subset = alpha(mask);
    assert(issorted(a_subset), sprintf('Conversion should be non-decreasing at I=%.1f', I(ii)));
end
fprintf('[PASS] evaluate: conversion is non-decreasing with time.\n');

%% 5. Inverse (solve_time_to_alpha) — round-trip consistency
target_alpha = 0.3;
I_test = 10;
t_required = model.solve_time_to_alpha(target_alpha, I_test, p);

% Verify round-trip: evaluate at the returned time should give target_alpha
alpha_check = model.evaluate(I_test, t_required, p);
tol = 1e-6;
assert(abs(alpha_check - target_alpha) < tol, ...
    sprintf('Round-trip failed: expected %.4f, got %.4f', target_alpha, alpha_check));
fprintf('[PASS] solve_time_to_alpha round-trip: error < %.1e\n', tol);

% Zero intensity should return Inf
t_inf = model.solve_time_to_alpha(target_alpha, 0, p);
assert(isinf(t_inf), 'Zero intensity must return Inf time.');
fprintf('[PASS] solve_time_to_alpha: zero intensity -> Inf.\n');

%% 6. generate_synthetic_data
intensities = [5, 10, 20];
time_vec = linspace(0, 120, 50);
data = model.generate_synthetic_data(p, intensities, time_vec, false);

assert(istable(data), 'Output must be a table.');
assert(height(data) == numel(intensities) * numel(time_vec), 'Row count mismatch.');
expected_vars = {'Time_s', 'Intensity_mW', 'Conversion'};
for i = 1:numel(expected_vars)
    assert(any(strcmp(data.Properties.VariableNames, expected_vars{i})), ...
        sprintf('Missing column: %s', expected_vars{i}));
end
fprintf('[PASS] generate_synthetic_data: correct table shape and columns.\n');

%% Summary
fprintf('\n======== All tests PASSED ========\n\n');
