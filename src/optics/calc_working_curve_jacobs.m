function [h_cure, e_vec, t_vec] = calc_working_curve_jacobs(I0, mu, depth_max, N, t_vec, alpha_crit, kinetic_params)
    % CALC_WORKING_CURVE_JACOBS  Compute a Jacobs working curve (cure depth vs. energy).
    %
    %   Couples a Beer-Lambert 1D optics model with the Tu et al. kinetic
    %   model to estimate cure depth as a function of applied surface energy.
    %   The result is a "Jacobs working curve" commonly used in the
    %   development and characterization of photopolymer resins for
    %   stereolithography and volumetric additive manufacturing.
    %
    %   This function:
    %     1. Computes the depth-resolved intensity profile via intensity_model_1D.
    %     2. Sweeps over a time vector; at each time, evaluates conversion vs. depth
    %        using TuKineticModel.evaluate.
    %     3. Finds the cure depth at each time using estimate_cure_height.
    %     4. Returns cure depth vs. surface energy.
    %
    %   Args:
    %       I0             : Surface intensity (mW/cm^2)
    %       mu             : Attenuation coefficient (1/cm)
    %       depth_max      : Maximum simulation depth (cm)
    %       N              : Number of spatial sample points
    %       t_vec          : Vector of exposure times to sweep (s)
    %       alpha_crit     : Critical fractional conversion defining "cured"
    %       kinetic_params : Struct with TuKineticModel parameters:
    %                        .k, .omega, .m, .alpha_u, .E_inhib
    %
    %   Returns:
    %       h_cure : Vector of estimated cure depths (cm), one per time step
    %       e_vec  : Vector of surface energies (mJ/cm^2), I0 * t_vec
    %       t_vec  : The input time vector (echoed back for convenience)
    %
    %   Example:
    %       model = TuKineticModel();
    %       p = model.default_params();
    %       t = linspace(0, 20, 100);
    %       [h, E, t] = calc_working_curve_jacobs(100, 2.5, 2, 500, t, 0.4, p);
    %       plot(E, h);
    %       xlabel('Surface Energy (mJ/cm^2)'); ylabel('Cure Depth (cm)');
    %
    %   See also: intensity_model_1D, estimate_cure_height, TuKineticModel

    % 1. Compute the depth-resolved intensity (time-independent)
    [I_z, z] = intensity_model_1D(I0, mu, depth_max, N);

    % 2. Create kinetic model instance
    model = TuKineticModel();

    % 3. Sweep over time vector
    h_cure = zeros(size(t_vec));

    for i = 1:length(t_vec)
        t = t_vec(i);

        % Evaluate conversion at every depth for this exposure time
        t_broadcast = repmat(t, size(I_z));
        [alpha_z, ~] = model.evaluate(I_z, t_broadcast, kinetic_params);

        % Find the cure depth (where conversion crosses alpha_crit)
        h_cure(i) = estimate_cure_height(z, alpha_z, alpha_crit);
    end

    % 4. Compute corresponding surface energies
    e_vec = I0 * t_vec;
end
