classdef CALOptimizer < TomographicOptimizer
    % CALOptimizer  Projection-space (CAL) optimization for tomographic printing.
    %
    %   Iteratively refines a sinogram in projection space using an
    %   adaptive threshold, a ramp (Ram-Lak) filter, and momentum-based
    %   gradient descent.

    properties
        lr                  % Learning rate
        momentum            % Momentum coefficient for update rule
        sigmoid_sharpness   % Sharpness of the soft sigmoid in adaptive threshold
    end

    methods
        function obj = CALOptimizer(target_image, num_angles, iterations, options)
            % CALOptimizer  Construct the CAL optimizer.
            %
            %   obj = CALOptimizer(target_image, num_angles, iterations, Name=Value)
            %
            %   Name-Value Arguments (in addition to base-class options):
            %       learning_rate     – (default 0.2)
            %       momentum          – (default 0.8)
            %       sigmoid_sharpness – (default 10.0)
            %       padding_factor    – (default 0.2)
            arguments
                target_image  (:,:) double
                num_angles    (1,1) double
                iterations    (1,1) double
                options.learning_rate     (1,1) double = 0.2
                options.momentum          (1,1) double = 0.8
                options.sigmoid_sharpness (1,1) double = 10.0
                options.padding_factor    (1,1) double = 0.2
            end

            % Call base-class constructor
            obj@TomographicOptimizer(target_image, num_angles, iterations, ...
                padding_factor = options.padding_factor);

            obj.lr                = options.learning_rate;
            obj.momentum          = options.momentum;
            obj.sigmoid_sharpness = options.sigmoid_sharpness;
        end

        function run_optimization(obj, initial_sinogram)
            % run_optimization  Execute the CAL iterative algorithm.
            %
            %   run_optimization(obj)                    – initial sinogram from target
            %   run_optimization(obj, initial_sinogram)  – uses supplied sinogram
            arguments
                obj
                initial_sinogram double = []
            end

            if ~isempty(initial_sinogram)
                fprintf('Using provided sinogram.\n');
                expected_shape = [obj.image_size, obj.num_angles];
                if ~isequal(size(initial_sinogram), expected_shape)
                    fprintf('Resizing initial sinogram from [%s] to [%s].\n', ...
                        num2str(size(initial_sinogram)), num2str(expected_shape));
                    sinogram = imresize(initial_sinogram, expected_shape);
                else
                    sinogram = initial_sinogram;
                end
            else
                fprintf('Generating initial sinogram from target image.\n');
                sinogram = radon(obj.target, obj.theta);
            end

            % Apply initial ramp (Ram-Lak) filter to sinogram
            sinogram = apply_ramp_filter(obj, sinogram);
            sinogram = max(sinogram, 0);

            prev_update = zeros(size(sinogram));

            fprintf('Running %s for %d iterations...\n', class(obj), obj.iterations);

            % --- CAL iteration loop ------------------------------------
            for iter = 1:obj.iterations
                dose = iradon(sinogram, obj.theta, ...
                    'linear', 'none', 1, obj.image_size);

                % Normalise dose
                max_dose = max(dose(:));
                if max_dose > 0
                    dose = dose / max_dose;
                end

                % Adaptive threshold → soft sigmoid result
                result    = adaptive_threshold(obj, dose);
                error_img = result - obj.target;

                % Forward-project the error
                error_sino    = radon(error_img, obj.theta);
                filtered_error = apply_ramp_filter(obj, error_sino);

                % Momentum-based update
                update_direction = obj.momentum * prev_update + ...
                                   (1 - obj.momentum) * filtered_error;
                sinogram    = sinogram - obj.lr * update_direction;
                prev_update = update_direction;

                sinogram = max(sinogram, 0);

                % Progress indication
                if mod(iter, max(1, round(obj.iterations/10))) == 0
                    fprintf('  Iteration %d / %d\n', iter, obj.iterations);
                end
            end

            % --- Store final results -----------------------------------
            obj.final_sinogram = sinogram;
            obj.final_dose = iradon(obj.final_sinogram, obj.theta, ...
                'linear', 'none', 1, obj.image_size);

            final_max = max(obj.final_dose(:));
            if final_max > 0
                obj.final_result = adaptive_threshold(obj, obj.final_dose / final_max) > 0.5;
            else
                fprintf('Error – please check code.\n');
                obj.final_result = zeros(size(obj.final_dose));
            end

            fprintf('Done.\n');
        end
    end

    methods (Access = private)
        function result = adaptive_threshold(obj, dose)
            % adaptive_threshold  Find optimal threshold and apply soft sigmoid.
            test_thresholds = linspace(min(dose(:)), max(dose(:)), 100);
            target_mask     = obj.target > 0.5;
            background_mask = ~target_mask;

            scores = zeros(size(test_thresholds));
            for k = 1:numel(test_thresholds)
                binarized   = dose > test_thresholds(k);
                in_target   = sum(binarized(target_mask))     / sum(target_mask(:));
                in_bg       = sum(binarized(background_mask)) / sum(background_mask(:));
                scores(k)   = in_target - in_bg;
            end

            [~, best_idx]      = max(scores);
            threshold_optimal  = test_thresholds(best_idx);

            % Soft sigmoid
            result = 1 ./ (1 + exp(-obj.sigmoid_sharpness * (dose - threshold_optimal)));
        end

        function filtered = apply_ramp_filter(obj, sino)
            % apply_ramp_filter  Apply a Ram-Lak ramp filter column-wise to a sinogram.
            n_rows   = size(sino, 1);
            fft_len  = 2^nextpow2(n_rows);
            ramp     = abs( ((0:fft_len-1)' / fft_len) - 0.5 );  % centered
            % Use fftfreq-style ramp: [0, 1/N, 2/N, ..., 0.5, -(0.5-1/N), ..., -1/N]
            ramp     = abs([0:fft_len/2, -(fft_len/2-1):-1]' / fft_len);

            sino_padded = zeros(fft_len, size(sino, 2));
            sino_padded(1:n_rows, :) = sino;
            sino_fft    = fft(sino_padded, [], 1);
            filtered_fft = sino_fft .* ramp;
            filtered_full = real(ifft(filtered_fft, [], 1));
            filtered = filtered_full(1:n_rows, :);
        end
    end
end
