classdef TuKineticModel < KineticModel
    % TuKineticModel  Kinetic model based on Tu et al. 'practical' model: https://doi.org/10.1016/j.addma.2022.103102
    %
    %   Implements the KineticModel interface for the autocatalytic
    %   photopolymerization model with inhibition:
    %
    %       alpha = alpha_u - [ alpha_u^(1-m) - (1-m)*k*(I^omega)*t_eff ]^(1/(1-m))
    %
    %   where t_eff = max(0, t - E_inhib/I).
    %
    %   Parameters:
    %       k       - Rate constant
    %       omega   - Intensity exponent
    %       m       - Reaction order
    %       alpha_u - Ultimate conversion
    %       E_inhib - Inhibition energy (mJ/cm^2)
    %
    %   Example:
    %       model = TuKineticModel();
    %       p = model.default_params();
    %       alpha = model.evaluate(10, 30, p);

    properties (SetAccess = protected)
        param_names = {'k', 'omega', 'm', 'alpha_u', 'E_inhib'}
    end

    % ==== Abstract interface implementation ====
    methods
        function [alpha, t_eff] = evaluate(~, intensity, time, params)
            %EVALUATE  Forward Tu kinetic model.
            %
            %   [alpha, t_eff] = evaluate(obj, intensity, time, params)
            %
            %   Args:
            %       intensity : Vector/matrix of Intensity (mW/cm^2)
            %       time      : Vector/matrix of Time (s)
            %       params    : Struct with .k, .omega, .m, .alpha_u, .E_inhib
            %
            %   Returns:
            %       alpha     : Fractional conversion (0 to 1)
            %       t_eff     : Effective reaction time (t - t_inhib)

            k     = params.k;
            w     = params.omega;
            m     = params.m;
            a_u   = params.alpha_u;
            E_inh = params.E_inhib;

            % Inhibition time
            t_inhib = zeros(size(intensity));
            mask = intensity > 0;
            t_inhib(mask) = E_inh ./ intensity(mask);

            t_eff = time - t_inhib;
            t_eff(t_eff < 0) = 0;

            % Integrated rate equation
            dose_factor = (intensity .^ w) .* t_eff;

            term1 = a_u^(1 - m);
            term2 = (1 - m) * k * dose_factor;
            inner_term = term1 - term2;
            inner_term(inner_term < 0) = 0;

            power_factor = 1 / (1 - m);
            alpha = a_u - (inner_term .^ power_factor);
            alpha(alpha < 0) = 0;
            alpha(alpha > a_u) = a_u;
        end
        
        function [alpha, alpha_history] = evaluate_sequential(~, intensity_stack, dt_per_slice, params)
            %EVALUATE_SEQUENTIAL  Forward Tu kinetic model for time-varying exposure.
            %
            %   [alpha, alpha_history] = evaluate_sequential(obj, intensity_stack, dt_per_slice, params)
            %
            %   Evaluates conversion by stepping through each slice (time step)
            %   and accumulating energy/dose according to the Tu autocatalytic
            %   model with inhibition.
            %
            %   Args:
            %       intensity_stack : 3D matrix (X x Y x TimeStep) of Intensity (mW/cm^2)
            %       dt_per_slice    : Scalar time per slice (s)
            %       params          : Struct with .k, .omega, .m, .alpha_u, .E_inhib
            %
            %   Returns:
            %       alpha           : Final fractional conversion map (X x Y)
            %       alpha_history   : 3D matrix (X x Y x TimeStep) tracking conversion
            
            k     = params.k;
            w     = params.omega;
            m     = params.m;
            a_u   = params.alpha_u;
            eoi   = params.E_inhib;
            
            [nr, nc, num_slices] = size(intensity_stack);
            
            % Initialize state maps
            map_alpha = zeros(nr, nc);
            map_E     = zeros(nr, nc);
            map_dt_rxn = zeros(nr, nc);
            
            return_history = nargout > 1;
            if return_history
                alpha_history = zeros(nr, nc, num_slices);
            end
            
            for i = 1:num_slices
                map_I = intensity_stack(:, :, i);
                map_E_i = map_I * dt_per_slice;
                
                map_E_old = map_E;
                map_E_new = map_E_old + map_E_i;
                map_E     = map_E_new;
                
                % Check the pixel state:
                %    Active - The px overcame inhibition previously
                %    Trans  - The px is overcoming inhibition in the current loop.
                mask_active = (map_E_old >= eoi);
                map_dt_rxn(mask_active) = dt_per_slice;
                
                mask_trans = (map_E_old < eoi) & (map_E_new >= eoi);
                if any(mask_trans(:))
                    % Calculate what percent of the energy applies to polymerization.
                    E_req                  = eoi - map_E_old(mask_trans);
                    I_trans                = map_I(mask_trans);
                    t_inhib                = E_req ./ (I_trans + 1e-12);
                    map_dt_rxn(mask_trans) = max(0, dt_per_slice - t_inhib);
                end
                
                % Kinetic Update
                mask_active_px = (map_dt_rxn > 0);
                if any(mask_active_px(:))
                    alpha_old = map_alpha(mask_active_px);
                    I_active  = map_I(mask_active_px);
                    dt_active = map_dt_rxn(mask_active_px);
                    
                    dose_term = (I_active .^ w) .* dt_active;
                    term_state = (a_u - alpha_old) .^ (1 - m);
                    term_step = (1 - m) * k .* dose_term;
                    
                    term_new = max(0, term_state - term_step);
                    map_alpha(mask_active_px) = a_u - term_new .^ (1 / (1 - m));
                end
                
                if return_history
                    alpha_history(:, :, i) = map_alpha;
                end
                
                % Reset reaction dt for next loop
                map_dt_rxn(:) = 0;
            end
            
            alpha = map_alpha;
        end

        function time_req = solve_time_to_alpha(~, target_alpha, intensity, params)
            %SOLVE_TIME_TO_ALPHA  Inverse Tu kinetic model.
            %
            %   time_req = solve_time_to_alpha(obj, target_alpha, intensity, params)
            %
            %   Solves for the time required to reach a target conversion at
            %   a given (average) intensity. NOTE: assumes constant intensity,
            %   which is an approximation for time-varying exposures.
            %
            %   Args:
            %       target_alpha : Desired fractional conversion
            %       intensity    : Intensity (mW/cm^2)
            %       params       : Struct with .k, .omega, .m, .alpha_u, .E_inhib
            %
            %   Returns:
            %       time_req     : Total seconds to reach target_alpha

            k     = params.k;
            w     = params.omega;
            m     = params.m;
            a_u   = params.alpha_u;
            E_inh = params.E_inhib;

            if target_alpha >= a_u
                warning('Target alpha exceeds ultimate conversion. Returning Inf.');
                time_req = inf(size(intensity));
                return;
            end

            term_A = (a_u - target_alpha) .^ (1 - m);
            term_B = a_u .^ (1 - m);

            dose_factor_req = (term_B - term_A) ./ ((1 - m) * k);

            t_eff = dose_factor_req ./ (intensity .^ w);
            t_inhib = E_inh ./ intensity;

            time_req = t_eff + t_inhib;
            time_req(intensity <= 0) = Inf;
        end

        function params = default_params(~)
            %DEFAULT_PARAMS  Return a default parameter struct for the Tu model.
            params.k       = 0.3;
            params.omega   = 0.71;
            params.m       = 4.4;
            params.alpha_u = 0.74;
            params.E_inhib = 4.6;
        end
    end

    % ==== Tu-specific estimation helpers ====
    methods
        function [fit_oi, inhib_times, inv_I] = calc_eoi(~, intensities, raw_data, threshold)
            %CALC_EOI  Determine inhibition energy by finding onset times.
            %
            %   [fit_oi, inhib_times, inv_I] = calc_eoi(obj, intensities, raw_data, threshold)
            %
            %   Fits a linear relationship between 1/I and the inhibition
            %   (onset) time to estimate the inhibition energy E_oi.
            %
            %   Args:
            %       intensities : Vector of intensity levels
            %       raw_data    : Table with Time_s, Intensity_mW, Conversion
            %       threshold   : Conversion threshold to detect onset
            %
            %   Returns:
            %       fit_oi      : cfit object (slope = E_oi)
            %       inhib_times : Vector of onset times per intensity
            %       inv_I       : 1 ./ intensities

            inhib_times = zeros(length(intensities), 1);
            inv_I = 1 ./ intensities;

            for i = 1:length(intensities)
                I = intensities(i);
                idx = raw_data.Intensity_mW == I;
                t = raw_data.Time_s(idx);
                a = raw_data.Conversion(idx);

                start_idx = find(a > threshold, 1);
                if isempty(start_idx)
                    start_idx = 1;
                end
                inhib_times(i) = t(start_idx);
            end

            ft = fittype('a*x', 'independent', 'x', 'dependent', 'y');
            fit_oi = fit(inv_I, inhib_times, ft);
        end

        function [omega, p, log_I, log_R] = calc_omega(~, intensities, raw_data, target_alpha)
            %CALC_OMEGA  Estimate the intensity exponent omega from log-log analysis.
            %
            %   [omega, p, log_I, log_R] = calc_omega(obj, intensities, raw_data, target_alpha)
            %
            %   Calculates the rate of conversion at a given alpha for each
            %   intensity, then fits a log-log relationship to extract omega.
            %
            %   Args:
            %       intensities  : Vector of intensity levels
            %       raw_data     : Table with Time_s, Intensity_mW, Conversion
            %       target_alpha : Conversion value at which to measure the rate
            %
            %   Returns:
            %       omega : Estimated intensity exponent
            %       p     : Polyfit coefficients [slope, intercept]
            %       log_I : log(intensity) values used
            %       log_R : log(rate) values used

            rates = zeros(length(intensities), 1);

            for i = 1:length(intensities)
                I = intensities(i);
                idx = raw_data.Intensity_mW == I;
                t = raw_data.Time_s(idx);
                a = raw_data.Conversion(idx);

                [t, sort_idx] = sort(t);
                a = a(sort_idx);

                a_smooth = smoothdata(a, 'gaussian', 10);
                dadt = gradient(a_smooth, t);

                [~, loc] = min(abs(a_smooth - target_alpha));

                if isempty(loc) || dadt(loc) <= 0
                    warning('Could not find valid rate at alpha=%.2f for I=%.2f', target_alpha, I);
                    rates(i) = NaN;
                else
                    rates(i) = dadt(loc);
                end
            end

            valid_idx = ~isnan(rates) & rates > 0;
            log_I = log(intensities(valid_idx));
            log_R = log(rates(valid_idx));

            if isempty(log_I)
                error('Could not find valid rates for calc_omega.');
            end

            p = polyfit(log_I, log_R, 1);
            omega = p(1);
        end
    end

    % ==== Protected: fitting parameter packing for base-class fit() ====
    methods (Access = protected)
        function lb = get_lower_bounds(~)
            %GET_LOWER_BOUNDS  Lower bounds for [alpha_u, k, m].
            lb = [0, 0, 1.01];
        end

        function ub = get_upper_bounds(~)
            %GET_UPPER_BOUNDS  Upper bounds for [alpha_u, k, m].
            ub = [1, 100, 10];
        end

        function params = unpack_free_params(~, beta, fixed_params)
            %UNPACK_FREE_PARAMS  Combine fitted [alpha_u, k, m] with fixed omega & E_inhib.
            %
            %   The fitting convention for the Tu model is:
            %       beta = [alpha_u, k, m]     (free)
            %       fixed_params.omega         (fixed)
            %       fixed_params.E_inhib       (fixed)
            params.alpha_u = beta(1);
            params.k       = beta(2);
            params.m       = beta(3);
            params.omega   = fixed_params.omega;
            params.E_inhib = fixed_params.E_inhib;
        end
    end
end
