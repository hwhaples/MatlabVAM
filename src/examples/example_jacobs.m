%% example_jacobs.m — Estimated Jacobs Working Curve
%
%   This example computes and plots a "Jacobs working curve" that shows
%   cure depth as a function of surface energy (mJ/cm^2). The working
%   curve couples a Beer-Lambert 1D optics model with the Tu et al.
%   phenomenological kinetic model.
%
%   The plot can be read as: for a given applied surface energy (I0 * t),
%   how deep into the resin does curing occur?
%
%   This model does not consider how Beer's law may be modified by the
%   curing resin.
%
%   See also: calc_working_curve_jacobs, intensity_model_1D,
%             estimate_cure_height, TuKineticModel

%% Robust path setup
scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(fileparts(scriptDir)); % parent/parent (src/examples -> root)

addpath(fullfile(projectRoot, 'src'));
addpath(fullfile(projectRoot, 'src', 'kinetics'));
addpath(fullfile(projectRoot, 'src', 'optics'));
addpath(fullfile(projectRoot, 'src', 'utils'));

%% 1. Define optical parameters
I0        = 100;    % Surface intensity (mW/cm^2)
mu        = 2.5;    % Attenuation coefficient (1/cm)
depth_max = 2.0;    % Maximum simulation depth (cm)
N         = 500;    % Spatial resolution (number of depth points)

%% 2. Define kinetic parameters (Tu et al. model)
model = TuKineticModel();
kinetic_params = model.default_params();

% Override defaults for a specific resin if desired:
kinetic_params.k       = 0.31;
kinetic_params.m       = 4.62;
kinetic_params.alpha_u = 0.75;
kinetic_params.omega   = 0.71;
kinetic_params.E_inhib = 4.77;  % mJ/cm^2

%% 3. Define cure threshold and time sweep
alpha_crit = 0.4;    % Critical fractional conversion for "cured"
t_max      = 20;     % Maximum exposure time (s)
t_steps    = 100;    % Number of time steps
t_vec      = linspace(0, t_max, t_steps);

%% 4. Compute the Jacobs working curve
[h_cure, e_vec, t_vec] = calc_working_curve_jacobs( ...
    I0, mu, depth_max, N, t_vec, alpha_crit, kinetic_params);

%% 5. Plot: Cure Depth vs. Surface Energy (the Jacobs curve)
figure('Color', 'w');

subplot(1, 2, 1);
plot(e_vec, h_cure, 'b-', 'LineWidth', 2);
xlabel('Surface Energy (mJ/cm^2)');
ylabel('Cure Depth (cm)');
title('Jacobs Working Curve');
subtitle(sprintf('I_0 = %.0f mW/cm^2,  \\mu = %.1f cm^{-1},  \\alpha_{crit} = %.2f', ...
    I0, mu, alpha_crit));
grid on;

% Mark inhibition energy on the energy axis
xline(kinetic_params.E_inhib, ':k', 'Label', ...
    sprintf('E_{inhib} = %.2f mJ/cm^2', kinetic_params.E_inhib));

subplot(1, 2, 2);
plot(t_vec, h_cure, 'r-', 'LineWidth', 2);
xlabel('Exposure Time (s)');
ylabel('Cure Depth (cm)');
title('Cure Depth vs. Exposure Time');
subtitle(sprintf('I_0 = %.0f mW/cm^2,  \\mu = %.1f cm^{-1}', I0, mu));
grid on;

% Mark inhibition time on the time axis
t_inhib_surface = kinetic_params.E_inhib / I0;
xline(t_inhib_surface, ':k', 'Label', ...
    sprintf('t_{inhib} = %.3f s', t_inhib_surface));