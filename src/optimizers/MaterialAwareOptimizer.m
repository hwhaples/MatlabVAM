classdef MaterialAwareOptimizer < OSMOOptimizer
    % MaterialAwareOptimizer  Object-Space optimization with Beer's Law.
    %
    %   Inherits from OSMOOptimizer and overrides the back-projection step
    %   to use a material-aware Beer's law forward projection instead of
    %   the standard uniform-medium iradon.
    
    properties
        mu                  % Attenuation coefficient in pixel units (1/px)
        vial_radius_px      % Radius of the vial domain in pixels
        kinetic_model       % Kinetic model instance (e.g., TuKineticModel)
        exposure_time       % Scalar exposure time for proper conversion evaluation
        alpha_crit          % Structural threshold for fractional conversion
        target_peak_intensity % Target physical peak intensity for the optical system (mW/cm^2)
    end
    
    methods
        function obj = MaterialAwareOptimizer(target_image, num_angles, iterations, mu, vial_radius_px, kinetic_model, exposure_time, alpha_crit, options)
            % MaterialAwareOptimizer  Construct the optimizer.
            %
            % All name-value options for OSMOOptimizer are supported.
            arguments
                target_image    (:,:) double
                num_angles      (1,1) double
                iterations      (1,1) double
                mu              (1,1) double
                vial_radius_px  (1,1) double
                kinetic_model   KineticModel
                exposure_time   (1,1) double
                alpha_crit      (1,1) double
                
                % OSMO Options
                options.target_peak_intensity  (1,1) double  = 1.0
                options.dose_high              (1,1) double  = 0.35 %0.8
                options.dose_low               (1,1) double  = 0.27 %0.6
                options.alpha                  (1,1) double  = 0.1
                options.beta                   (1,1) double  = 0.3
                options.padding_factor         (1,1) double  = 0.2
                options.calculate_metrics      (1,1) logical = false
                options.ver_threshold          double        = []
                options.early_stopping_patience (1,1) double = 5
            end
            
            % Pass OSMO-specific options up to the base constructor
            osmo_options = options;
            osmo_options = rmfield(osmo_options, 'target_peak_intensity');
            osmo_args = namedargs2cell(osmo_options);
            obj@OSMOOptimizer(target_image, num_angles, iterations, osmo_args{:});
            
            obj.mu = mu;
            obj.vial_radius_px = vial_radius_px;
            obj.kinetic_model = kinetic_model;
            obj.exposure_time = exposure_time;
            obj.alpha_crit = alpha_crit;
            obj.target_peak_intensity = options.target_peak_intensity;
        end
        
        function conversion_map = evaluate_conversion(obj, peak_intensity)
            % evaluate_conversion  Calculates sequential conversion map from current dose state
            arguments
                obj
                peak_intensity (1,1) double = obj.target_peak_intensity
            end
            if isempty(obj.final_dose)
                error('Optimizer must be run before evaluating conversion.');
            end
            
            % Generate the physical slice projection forward trace based on final optimized result
            sinogram         = radon(obj.final_result, obj.theta);
            sinogram_clipped = max(0, sinogram);
            
            % Compute the full 3D spatiotemporal stack
            [I_stack, ~, ~] = evaluate_dose_stack( ...
                sinogram_clipped, obj.theta, obj.mu, ...
                obj.vial_radius_px, obj.image_size ...
            );
            
            % Must re-normalize the slice sequence corresponding to target physical intensities 
            % to properly represent the physical machine
            max_I = max(I_stack(:));
            if max_I > 0
                I_stack = (I_stack ./ max_I) .* peak_intensity;
            end
            
            p = obj.kinetic_model.default_params();
            
            % Use evaluate_sequential on the full 3D spatiotemporal stack
            num_slices = length(obj.theta);
            dt = obj.exposure_time / num_slices;
            
            conversion_map = obj.kinetic_model.evaluate_sequential(I_stack, dt, p);
        end
        
        function cure_map = evaluate_cure_height(obj, max_depth_px, num_z_pts, peak_intensity)
            % evaluate_cure_height  Estimates out-of-plane cure depth (in pixels) for each pixel in the slice.
            arguments
                obj
                max_depth_px   (1,1) double = 100
                num_z_pts      (1,1) double = 500
                peak_intensity (1,1) double = obj.target_peak_intensity
            end
            
            if isempty(obj.final_dose)
                error('Optimizer must be run before evaluating cure height.');
            end
            
            p = obj.kinetic_model.default_params();
            z = linspace(0, max_depth_px, num_z_pts)';
            
            % 1. Evaluate surface equivalent sequential sequence
            sinogram         = radon(obj.final_result, obj.theta);
            sinogram_clipped = max(0, sinogram);
            [I_stack, ~, ~] = evaluate_dose_stack(sinogram_clipped, obj.theta, obj.mu, obj.vial_radius_px, obj.image_size);
            
            max_I = max(I_stack(:));
            if max_I > 0
                I_stack = (I_stack ./ max_I) .* peak_intensity;
            end
            
            [nr, nc, num_slices] = size(I_stack);
            dt = obj.exposure_time / num_slices;
            
            cure_map = zeros(nr, nc);
            
            % Loop over each spatial pixel to find its cure depth sequence into z
            for c = 1:nc
                for r = 1:nr
                    pixel_I_seq = squeeze(I_stack(r, c, :));
                    if all(pixel_I_seq == 0)
                        cure_map(r, c) = 0;
                        continue;
                    end
                    
                    % 1D Attenuation out-of-plane
                    I_z_seqs = reshape(pixel_I_seq, 1, 1, num_slices) .* reshape(exp(-obj.mu * z), num_z_pts, 1, 1);
                    
                    % Evaluate kinetics sequentially
                    alpha_z = squeeze(obj.kinetic_model.evaluate_sequential(I_z_seqs, dt, p));
                    
                    % Find threshold crossing
                    cure_map(r, c) = estimate_cure_height(z, alpha_z, obj.alpha_crit);
                end
            end
        end
    end
    
    methods (Access = protected)
        function [reconstruction, sinogram_clipped] = reconstruct_dose(obj, model)
            % reconstruct_dose  Forward-project via radon, back-project via sequential physical kinetics
            sinogram        = radon(model, obj.theta);
            sinogram_clipped = max(0, sinogram);
            
            % Compute the full 3D spatiotemporal stack
            [I_stack, ~, ~] = evaluate_dose_stack( ...
                sinogram_clipped, obj.theta, obj.mu, ...
                obj.vial_radius_px, obj.image_size ...
            );
            
            % Normalise to target peak physical intensity 
            max_I = max(I_stack(:));
            if max_I > 0
                I_stack = (I_stack ./ max_I) .* obj.target_peak_intensity;
            end
            
            p = obj.kinetic_model.default_params();
            num_slices = length(obj.theta);
            dt = obj.exposure_time / num_slices;
            
            % Calculate the sequential physical fractional conversion map
            conversion_map = obj.kinetic_model.evaluate_sequential(I_stack, dt, p);
            
            % Return the thresholded structural threshold map (no binarization)
            reconstruction = double(conversion_map); % > obj.alpha_crit (for now we do not binarize)
        end
    end
end
