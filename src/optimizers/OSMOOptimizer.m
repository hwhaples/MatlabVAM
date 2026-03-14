classdef OSMOOptimizer < TomographicOptimizer
    % OSMOOptimizer  Object-Space optimization for tomographic printing.
    %
    %   Implements the OSMO algorithm that iteratively refines a 2D model
    %   to create a sinogram whose back-projection accurately forms the
    %   target shape while suppressing dose outside the part.
    %
    %   Reference
    %   ---------
    %   Object-space optimization of tomographic reconstructions for
    %   additive manufacturing, https://doi.org/10.1016/j.addma.2021.102367

    properties
        dose_high               % Upper dose target inside the part
        dose_low                % Lower dose target / threshold for excess
        alpha                   % Over-exposure correction learning rate
        beta                    % Under-exposure correction learning rate
        final_model             % Converged model (padded)

        % Early-stopping on VER
        ver_threshold           % VER value below which patience starts counting
        early_stopping_patience % Number of consecutive sub-threshold iters before stop
        patience_counter        % Internal counter
        iterations_completed    % Actual iterations run (may be < iterations)
    end

    methods
        function obj = OSMOOptimizer(target_image, num_angles, iterations, options)
            % OSMOOptimizer  Construct the OSMO optimizer.
            %
            %   obj = OSMOOptimizer(target_image, num_angles, iterations, Name=Value)
            %
            %   Name-Value Arguments (in addition to base-class options):
            %       dose_high              – (default 0.8)
            %       dose_low               – (default 0.6)
            %       alpha                  – over-exposure LR  (default 0.1)
            %       beta                   – under-exposure LR (default 0.3)
            %       padding_factor         – (default 0.2)
            %       calculate_metrics      – (default false)
            %       ver_threshold          – (default [], disabled)
            %       early_stopping_patience – (default 5)
            arguments
                target_image  (:,:) double
                num_angles    (1,1) double
                iterations    (1,1) double
                options.dose_high              (1,1) double  = 0.8 %0.8
                options.dose_low               (1,1) double  = 0.6 %0.6
                options.alpha                  (1,1) double  = 0.1
                options.beta                   (1,1) double  = 0.3
                options.padding_factor         (1,1) double  = 0.2
                options.calculate_metrics      (1,1) logical = false
                options.ver_threshold          double        = []
                options.early_stopping_patience (1,1) double = 5
            end

            % Call base-class constructor
            obj@TomographicOptimizer(target_image, num_angles, iterations, ...
                padding_factor    = options.padding_factor, ...
                calculate_metrics = options.calculate_metrics);

            obj.dose_high = options.dose_high;
            obj.dose_low  = options.dose_low;
            obj.alpha     = options.alpha;
            obj.beta      = options.beta;
            obj.threshold = (obj.dose_high + obj.dose_low) / 2.0;

            obj.ver_threshold           = options.ver_threshold;
            obj.early_stopping_patience = options.early_stopping_patience;
            obj.patience_counter        = 0;
            obj.final_model             = [];
            obj.iterations_completed    = [];
        end

        function run_optimization(obj, initial_model)
            % run_optimization  Execute the OSMO iterative algorithm.
            %
            %   run_optimization(obj)              – uses target as initial model
            %   run_optimization(obj, initial_model) – uses supplied model
            arguments
                obj
                initial_model double = []
            end

            fprintf('Running %s for %d iterations...\n', class(obj), obj.iterations);

            % --- 1. Initialise the model and masks ---------------------
            if ~isempty(initial_model)
                fprintf('Using initial model provided.\n');
                if ~isequal(size(initial_model), size(obj.target))
                    model = imresize(initial_model, size(obj.target));
                else
                    model = initial_model;
                end
                model = double(model);
            else
                fprintf('Using self.target.\n');
                model = double(obj.target);
            end

            mask_in  = obj.target > 0.5;
            mask_out = ~mask_in;

            previous_model = model;

            % --- 2. Iterative optimisation loop ------------------------
            for i = 1:obj.iterations
                [dose_i, ~] = reconstruct_dose(obj, model);

                % --- Metrics ---
                if obj.calculate_metrics
                    metrics    = obj.calc_metrics(dose_i, mask_in, mask_out);
                    ver_val    = metrics.ver;

                    norm_diff  = norm(model(:) - previous_model(:));
                    norm_prev  = norm(previous_model(:));
                    if norm_prev > 0
                        rel_change = norm_diff / norm_prev;
                    else
                        rel_change = 0;
                    end
                    obj.model_l2_norm_history(end+1) = rel_change;

                    % VER-based early stopping
                    if ~isempty(obj.ver_threshold) && ~isnan(ver_val)
                        if ver_val < obj.ver_threshold
                            obj.patience_counter = obj.patience_counter + 1;
                        else
                            obj.patience_counter = 0;
                        end
                        if obj.patience_counter >= obj.early_stopping_patience
                            fprintf('\nEarly stopping at iteration %d (VER %.4f < threshold %.4f)\n', ...
                                i, ver_val, obj.ver_threshold);
                            obj.iterations_completed = i;
                            break
                        end
                    end
                end

                previous_model = model;

                % 2.1  Subtract the unwanted dose
                dose_excess        = max(0, dose_i - obj.dose_low) .* mask_out;
                model_intermediate = model - dose_excess;

                % 2.2  Add desired missing dose
                [dose_intermediate, ~] = reconstruct_dose(obj, model_intermediate);
                dose_desired = max(0, obj.dose_high - dose_intermediate) .* mask_in;
                model        = model_intermediate + dose_desired;

                % Progress indication
                if mod(i, max(1, round(obj.iterations/10))) == 0
                    fprintf('  Iteration %d / %d\n', i, obj.iterations);
                end
            end

            % --- 3. Store final results --------------------------------
            obj.final_model = model;
            [obj.final_dose, obj.final_sinogram] = reconstruct_dose(obj, model);
            obj.final_result = obj.final_dose > obj.threshold;

            if isempty(obj.iterations_completed)
                obj.iterations_completed = obj.iterations;
            end

            fprintf('Done.\n');
        end
    end

    methods (Access = protected)
        function filtered = filter_model_high_pass(~, model)
            % filter_model_high_pass  Ram-Lak pre-sharpening in frequency domain.
            [n, m] = size(model);
            freq_y = ([0:n-1] / n);  freq_y(freq_y > 0.5) = freq_y(freq_y > 0.5) - 1;
            freq_x = ([0:m-1] / m);  freq_x(freq_x > 0.5) = freq_x(freq_x > 0.5) - 1;
            [fx, fy] = meshgrid(freq_x, freq_y);

            ramp_filter = sqrt(fx.^2 + fy.^2);

            model_ft    = fft2(model);
            filtered_ft = model_ft .* fftshift(ramp_filter);
            filtered    = real(ifft2(filtered_ft));
        end

        function [reconstruction, sinogram_clipped] = reconstruct_dose(obj, model)
            % reconstruct_dose  Forward-project, clip, back-project, normalise.
            sinogram        = radon(model, obj.theta);
            sinogram_clipped = max(0, sinogram);

            reconstruction  = iradon(sinogram_clipped, obj.theta, ...
                'linear', 'none', 1, obj.image_size);

            max_val = max(reconstruction(:));
            if max_val > 0
                reconstruction = reconstruction / max_val;
            end
        end
    end
end
