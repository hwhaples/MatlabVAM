classdef (Abstract) TomographicOptimizer < handle
    % TomographicOptimizer  Abstract base class for tomographic optimization algorithms.
    %
    %   All concrete optimizers (CAL, OSMO, etc.) inherit from this class,
    %   which provides padding, metric calculation, result retrieval, and
    %   standard plotting helpers.

    properties
        original_target     % Original (unpadded) target image
        num_angles          % Number of projection angles
        iterations          % Max number of iterations
        calculate_metrics   % Logical flag – record per-iteration metrics
        threshold           % Dose threshold for binarisation (default 0.5)

        padding_factor      % Fractional padding applied around the target
        pad_width           % Absolute padding in pixels
        target              % Padded target image
        image_size          % Side-length of the padded target (assumed square)
        theta               % Projection angles vector [deg]

        final_sinogram      % Sinogram after optimisation
        final_dose          % Dose (padded) after optimisation
        final_result        % Binarised result (padded) after optimisation

        % Per-iteration metric histories (populated when calculate_metrics == true)
        ver_history         % Voxel Error Rate
        pw_history          % Process Window
        ipdr_history        % In-Part Dose Range
        model_l2_norm_history % Relative model L2-norm change
    end

    methods
        function obj = TomographicOptimizer(target_image, num_angles, iterations, options)
            % TomographicOptimizer  Construct the base optimizer.
            %
            %   obj = TomographicOptimizer(target_image, num_angles, ...
            %             iterations, Name=Value)
            %
            %   Name-Value Arguments:
            %       padding_factor    – fraction of image size to pad (default 0.0)
            %       calculate_metrics – record metrics each iteration   (default false)
            arguments
                target_image  (:,:) double
                num_angles    (1,1) double
                iterations    (1,1) double
                options.padding_factor    (1,1) double  = 0.0
                options.calculate_metrics (1,1) logical = false
            end

            obj.original_target   = target_image;
            obj.num_angles        = num_angles;
            obj.iterations        = iterations;
            obj.calculate_metrics = options.calculate_metrics;
            obj.threshold         = 0.5;

            % Padding
            obj.padding_factor = options.padding_factor;
            obj.pad_width      = round(size(target_image, 1) * options.padding_factor);
            obj.target         = padarray(target_image, [obj.pad_width, obj.pad_width], 0, 'both');
            obj.image_size     = size(obj.target, 1);
            obj.theta          = linspace(0, 360, num_angles + 1);
            obj.theta(end)     = [];  % endpoint=False equivalent

            % Initialise results to empty
            obj.final_sinogram = [];
            obj.final_dose     = [];
            obj.final_result   = [];

            % Initialize metric history arrays
            if obj.calculate_metrics
                obj.ver_history          = [];
                obj.pw_history           = [];
                obj.ipdr_history         = [];
                obj.model_l2_norm_history = [];
            end
        end
    end

    % ---------- Concrete helper methods ----------
    methods
        function set_target(obj, target_image)
            % set_target  Replace the target image after construction.
            obj.original_target = target_image;
            obj.target     = padarray(target_image, [obj.pad_width, obj.pad_width], 0, 'both');
            obj.image_size = size(obj.target, 1);
        end

        function set_iterations(obj, n_iter)
            % set_iterations  Change the maximum iteration count.
            obj.iterations = n_iter;
        end

        function [sinogram, dose, result] = get_results(obj)
            % get_results  Return the optimised sinogram, dose, and binary result
            %   cropped back to the original target size.
            if isempty(obj.final_dose)
                sinogram = [];
                dose     = [];
                result   = [];
                return
            end
            sinogram = obj.final_sinogram;
            dose     = crop_to_original(obj, obj.final_dose);
            result   = crop_to_original(obj, obj.final_result);
        end

        function plot_results(obj, options)
            % plot_results  Show target, dose, and binary result side-by-side.
            arguments
                obj
                options.suptitle  string = "Optimization Results"
                options.save_path string = ""
            end

            [~, dose_crop, result_crop] = obj.get_results();
            if isempty(result_crop)
                fprintf('Optimization has not been run yet. Call run_optimization() first.\n');
                return
            end

            fig = figure('Name', options.suptitle);
            t = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
            title(t, options.suptitle, 'FontSize', 16);

            % Subplot 1: Target
            nexttile;
            imagesc(obj.original_target); colormap(parula); axis image off;
            title('Target');

            % Subplot 2: Final Dose
            nexttile;
            imagesc(dose_crop); colormap(parula); axis image off;
            title('Final Dose');
            colorbar;

            % Subplot 3: Final Result
            nexttile;
            imagesc(result_crop); colormap(parula); axis image off;
            title('Final Result');

            if strlength(options.save_path) > 0
                exportgraphics(fig, options.save_path, 'Resolution', 150);
                close(fig);
            end
        end

        function plot_dose_histogram(obj, options)
            % plot_dose_histogram  Histogram of dose in target vs. background.
            arguments
                obj
                options.title_str string = "Dose Histogram"
                options.save_path string = ""
            end

            [~, dose_crop, ~] = obj.get_results();
            if isempty(dose_crop)
                fprintf('Optimization not yet run. Call run_optimization() first.\n');
                return
            end

            max_dose = max(dose_crop(:));
            if max_dose > 0
                norm_dose = dose_crop / max_dose;
            else
                norm_dose = dose_crop;
            end

            nonzero_mask  = norm_dose > 0;
            target_mask   = obj.original_target > 0.5;
            target_doses  = norm_dose(target_mask  & nonzero_mask);
            bg_doses      = norm_dose(~target_mask & nonzero_mask);

            fig = figure('Name', char(options.title_str));
            hold on;
            histogram(bg_doses,     50, 'FaceColor', [0.255 0.412 0.882], 'FaceAlpha', 0.7, 'DisplayName', 'Background Dose');
            histogram(target_doses, 50, 'FaceColor', [1.0   0.549 0.0  ], 'FaceAlpha', 0.7, 'DisplayName', 'Target Dose');
            hold off;
            title(options.title_str, 'FontSize', 16);
            xlabel('Normalized Dose');
            ylabel('Pixel Count');
            legend('show');
            grid on;

            if strlength(options.save_path) > 0
                exportgraphics(fig, options.save_path, 'Resolution', 150);
                close(fig);
            end
        end

        function plot_performance_metrics(obj, options)
            % plot_performance_metrics  Plot VER, PW, and IPDR vs. iteration.
            arguments
                obj
                options.save_path string = ""
            end

            if isempty(obj.ver_history)
                fprintf('No performance metrics were recorded.\n');
                return
            end

            iters = 1:numel(obj.ver_history);

            fig = figure('Name', 'Performance Metrics');
            sgtitle('Performance Metrics vs. Iteration', 'FontSize', 16);

            subplot(3,1,1);
            plot(iters, obj.ver_history, 'r-'); grid on;
            ylabel('VER');

            subplot(3,1,2);
            plot(iters, obj.pw_history, 'b-'); grid on;
            ylabel('PW');
            yline(0, 'k--', 'Alpha', 0.5);

            subplot(3,1,3);
            plot(iters, obj.ipdr_history, 'g-'); grid on;
            ylabel('IPDR'); xlabel('Iteration');

            if strlength(options.save_path) > 0
                exportgraphics(fig, options.save_path, 'Resolution', 150);
                close(fig);
            end
        end

        function plot_convergence_metric(obj, var, options)
            % plot_convergence_metric  Plot a convergence variable vs. iteration.
            arguments
                obj
                var (:,1) double
                options.title_str string = "Convergence Plot"
                options.save_path string = ""
            end

            if ~obj.calculate_metrics || isempty(var)
                fprintf('No convergence metrics were recorded.\n');
                return
            end

            fig = figure('Name', char(options.title_str));
            plot(var, 'b-o', 'DisplayName', 'Relative Model Change');
            title(options.title_str, 'FontSize', 16);
            xlabel('Iteration'); ylabel('Relative Model Change');
            grid on; legend('show');

            if strlength(options.save_path) > 0
                exportgraphics(fig, options.save_path, 'Resolution', 150);
                close(fig);
            end
        end
    end

    % ---------- Protected helpers ----------
    methods (Access = protected)
        function img_out = crop_to_original(obj, image)
            % crop_to_original  Remove padding added during construction.
            if obj.pad_width == 0
                img_out = image;
                return
            end
            p = obj.pad_width;
            img_out = image(p+1:end-p, p+1:end-p);
        end

        function ver = calc_ver(obj, dose, inside_mask, outside_mask)
            % calc_ver  Voxel Error Rate.
            max_dose = max(dose(:));
            if max_dose == 0
                ver = NaN;
                return
            end
            result = (dose / max_dose) > obj.threshold;
            ver = sum(result(:) ~= inside_mask(:)) / numel(obj.target);
        end

        function pw = calc_pw(~, dose, inside_mask, outside_mask)
            % calc_pw  Process Window.
            ipd = dose(inside_mask);
            opd = dose(outside_mask);
            if ~isempty(ipd) && ~isempty(opd)
                pw = min(ipd) - max(opd);
            else
                pw = NaN;
            end
        end

        function ipdr = calc_ipdr(~, dose, inside_mask, outside_mask)
            % calc_ipdr  In-Part Dose Range.
            max_dose = max(dose(:));
            if max_dose == 0
                ipdr = NaN;
                return
            end
            dose_norm = dose / max_dose;
            ipd = dose_norm(inside_mask);
            if ~isempty(ipd)
                ipdr = max(ipd) - min(ipd);
            else
                ipdr = NaN;
            end
        end

        function metrics = calc_metrics(obj, dose, inside_mask, outside_mask)
            % calc_metrics  Compute all metrics and (optionally) append to history.
            ver_val  = obj.calc_ver(dose, inside_mask, outside_mask);
            pw_val   = obj.calc_pw(dose, inside_mask, outside_mask);
            ipdr_val = obj.calc_ipdr(dose, inside_mask, outside_mask);

            if obj.calculate_metrics
                obj.ver_history(end+1)  = ver_val;
                obj.pw_history(end+1)   = pw_val;
                obj.ipdr_history(end+1) = ipdr_val;
            end

            metrics.ver  = ver_val;
            metrics.pw   = pw_val;
            metrics.ipdr = ipdr_val;
        end
    end

    % ---------- Abstract interface ----------
    methods (Abstract)
        run_optimization(obj)
    end
end
