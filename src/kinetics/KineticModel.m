classdef (Abstract) KineticModel < handle
    % KineticModel  Abstract base class for chemical kinetic models.
    %
    %   Any kinetic model that maps (intensity, time) -> fractional conversion
    %   should subclass KineticModel and implement the abstract methods.
    %
    %   This enables generic fitting, synthetic data generation, and
    %   time-to-conversion solving across different photopolymerization
    %   (or other) kinetic models.

    properties (Abstract, SetAccess = protected)
        param_names   % Cell array of parameter names, e.g. {'k','omega','m','alpha_u','E_inhib'}
    end

    % ---- Abstract interface (must be implemented by subclasses) ----
    methods (Abstract)
        [alpha, t_eff] = evaluate(obj, intensity, time, params)
        % EVALUATE  Forward kinetic model (constant intensity assumption).
        %   [alpha, t_eff] = evaluate(obj, intensity, time, params)
        %
        %   Args:
        %       intensity : Vector/matrix of light intensity (mW/cm^2)
        %       time      : Vector/matrix of exposure time (s)
        %       params    : Struct whose fields match obj.param_names
        %
        %   Returns:
        %       alpha     : Fractional conversion (0 to 1)
        %       t_eff     : Effective reaction time (model-dependent)
        
        [alpha, alpha_history] = evaluate_sequential(obj, intensity_stack, dt_per_slice, params)
        % EVALUATE_SEQUENTIAL  Forward kinetic model for time-varying exposure.
        %   [alpha, alpha_history] = evaluate_sequential(obj, intensity_stack, dt_per_slice, params)
        %
        %   Args:
        %       intensity_stack : 3D matrix (X x Y x TimeStep) of light intensity (mW/cm^2)
        %       dt_per_slice    : Scalar exposure time per slice/timestep (s)
        %       params          : Struct whose fields match obj.param_names
        %
        %   Returns:
        %       alpha           : Final fractional conversion map (X x Y)
        %       alpha_history   : 3D matrix (X x Y x TimeStep) of conversion over time

        time_req = solve_time_to_alpha(obj, target_alpha, intensity, params)
        % SOLVE_TIME_TO_ALPHA  Inverse kinetic model.
        %   time_req = solve_time_to_alpha(obj, target_alpha, intensity, params)
        %
        %   Given a desired conversion and (average) intensity, returns the
        %   total time required to reach that conversion.
        %
        %   Args:
        %       target_alpha : Desired fractional conversion
        %       intensity    : Light intensity (mW/cm^2)
        %       params       : Struct whose fields match obj.param_names
        %
        %   Returns:
        %       time_req     : Time in seconds to reach target_alpha


        params = default_params(obj)
        % DEFAULT_PARAMS  Return a struct of default/initial-guess parameters.
        %   params = default_params(obj)
    end

    % ---- Concrete methods (model-agnostic, delegate to evaluate) ----
    methods
        function data = generate_synthetic_data(obj, params, intensities, time, add_noise, filename)
            %GENERATE_SYNTHETIC_DATA  Create test data using the kinetic model.
            %
            %   data = generate_synthetic_data(obj, params, intensities, time, add_noise)
            %   data = generate_synthetic_data(obj, params, intensities, time, add_noise, filename)
            %
            %   Args:
            %       params      : Struct with model parameters
            %       intensities : Vector of intensity values to sweep
            %       time        : Vector of time points
            %       add_noise   : Logical — add Gaussian noise to conversion
            %       filename    : (optional) Path to save the table as CSV
            %
            %   Returns:
            %       data        : Table with columns Time_s, Intensity_mW, Conversion

            data = table();

            for i = 1:length(intensities)
                I_val = intensities(i);

                I_vec = repmat(I_val, length(time), 1);
                t_vec = time(:);

                alpha = obj.evaluate(I_vec, t_vec, params);

                if add_noise
                    noise = 0.0005 * randn(size(alpha));
                    alpha = alpha + noise;
                    alpha(alpha < 0) = 0;
                end

                temp_table = table(t_vec, I_vec, alpha, ...
                    'VariableNames', {'Time_s', 'Intensity_mW', 'Conversion'});
                data = [data; temp_table]; %#ok<AGROW>
            end

            if nargin >= 6 && ~isempty(filename)
                writetable(data, filename);
            end
        end

        function [params_fitted, resnorm] = fit(obj, intensities, raw_data, beta0, fixed_params)
            %FIT  Least-squares fit of the kinetic model to experimental data.
            %
            %   [params_fitted, resnorm] = fit(obj, intensities, raw_data, beta0, fixed_params)
            %
            %   This is a generic fitter that calls obj.evaluate internally.
            %   Subclasses provide model-specific parameter packing/unpacking
            %   via pack_free_params / unpack_free_params.
            %
            %   Args:
            %       intensities  : Vector of intensity levels present in data
            %       raw_data     : Table with Time_s, Intensity_mW, Conversion
            %       beta0        : Initial guess vector [free parameters]
            %       fixed_params : Struct of parameters held fixed during fit
            %
            %   Returns:
            %       params_fitted : Struct with all fitted + fixed parameters
            %       resnorm       : Residual norm from lsqcurvefit

            % 1. Prepare data vectors
            all_I = [];
            all_t = [];
            all_alpha = [];

            for i = 1:length(intensities)
                I = intensities(i);
                idx = raw_data.Intensity_mW == I;

                all_I = [all_I; raw_data.Intensity_mW(idx)]; %#ok<AGROW>
                all_t = [all_t; raw_data.Time_s(idx)];       %#ok<AGROW>
                all_alpha = [all_alpha; raw_data.Conversion(idx)]; %#ok<AGROW>
            end

            xdata = [all_I, all_t]; % N x 2 matrix

            % 2. Build fitting function that unpacks beta -> params struct
            fitting_func = @(b, x) obj.fitting_wrapper_(b, x, fixed_params);

            % 3. Run optimization
            opts = optimset('Display', 'off', 'TolFun', 1e-8);
            lb = obj.get_lower_bounds();
            ub = obj.get_upper_bounds();

            [beta_fit, resnorm] = lsqcurvefit(fitting_func, beta0, xdata, all_alpha, lb, ub, opts);

            % 4. Unpack results
            params_fitted = obj.unpack_free_params(beta_fit, fixed_params);

            fprintf('------------------------------------------------\n');
            fprintf('Fitted Model Parameters:\n');
            names = obj.param_names;
            for i = 1:length(names)
                fprintf('  %-20s: %.4f\n', names{i}, params_fitted.(names{i}));
            end
            fprintf('------------------------------------------------\n');
        end
    end

    % ---- Protected methods for fitting (overridable by subclasses) ----
    methods (Access = protected)
        function alpha_pred = fitting_wrapper_(obj, beta, xdata, fixed_params)
            %FITTING_WRAPPER_  Bridge between lsqcurvefit and evaluate.
            I = xdata(:, 1);
            t = xdata(:, 2);
            p = obj.unpack_free_params(beta, fixed_params);
            alpha_pred = obj.evaluate(I, t, p);
        end

        function lb = get_lower_bounds(~)
            %GET_LOWER_BOUNDS  Default lower bounds for free parameters.
            %   Override in subclass for model-specific bounds.
            lb = [];
        end

        function ub = get_upper_bounds(~)
            %GET_UPPER_BOUNDS  Default upper bounds for free parameters.
            %   Override in subclass for model-specific bounds.
            ub = [];
        end

        function params = unpack_free_params(~, ~, ~)
            %UNPACK_FREE_PARAMS  Combine free (fitted) and fixed params into a struct.
            %   Must be overridden by subclasses to define parameter packing.
            error('KineticModel:NotImplemented', ...
                'Subclass must implement unpack_free_params for fitting.');
        end
    end
end
