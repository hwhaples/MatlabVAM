function [dose_stack, dose_map, vial_mask] = evaluate_dose_stack(sinogram, theta, mu, vial_radius_px, image_size)
    % EVALUATE_DOSE_STACK Reconstructs a 3D sequential dose field using Beer-Lambert attenuation.
    %
    %   [dose_stack, dose_map, vial_mask] = evaluate_dose_stack(sinogram, theta, mu, vial_radius_px, image_size)
    %
    %   Returns the accumulated dose map along with a 3D matrix (dose_stack)
    %   containing the instantaneous spatial intensity field for each projection angle.
    %   This is required for accurate kinetic sequence modeling.
    %
    % Inputs:
    %   sinogram       - [num_detectors x num_angles] projection data
    %   theta          - [1 x num_angles] projection angles in degrees
    %   mu             - Attenuation coefficient in pixel-space units (1/pixel)
    %   vial_radius_px - Radius of the circular vial domain (pixels)
    %   image_size     - Side length of the output square image (pixels)
    %
    % Outputs:
    %   dose_stack     - [image_size x image_size x num_angles] sequential intensity stack
    %   dose_map       - [image_size x image_size] accumulated photodose map
    %   vial_mask      - Logical mask of the circular vial domain
    
    dose_stack = zeros(image_size, image_size, length(theta));
    dose_map = zeros(image_size, image_size);
    
    cx = floor((image_size + 1)/2);
    cy = floor((image_size + 1)/2);
    
    [X_grid, Y_grid] = meshgrid(1:image_size, 1:image_size);
    x = X_grid - cx;
    y = cy - Y_grid; 
    
    r_sq = x.^2 + y.^2;
    vial_mask = r_sq <= vial_radius_px^2;
    
    x_valid = x(vial_mask);
    y_valid = y(vial_mask);
    num_valid = length(x_valid);
    
    num_sensor_bins = size(sinogram, 1);
    sensor_center = floor((num_sensor_bins + 1)/2);
    sensor_x = (1:num_sensor_bins)' - sensor_center;
    
    dose_valid = zeros(num_valid, 1);
    
    cos_th = cosd(theta);
    sin_th = sind(theta);
    
    % Scale factor for integral sum
    integral_scale = (pi / length(theta));
    
    for i = 1:length(theta)
        x_prime = x_valid .* cos_th(i) + y_valid .* sin_th(i);
        y_prime = -x_valid .* sin_th(i) + y_valid .* cos_th(i);
        
        I0 = interp1(sensor_x, sinogram(:, i), x_prime, 'linear', 0);
        
        rays_inside = (x_prime.^2 <= vial_radius_px^2);
        distance_traveled = zeros(num_valid, 1);
        
        if any(rays_inside)
            x_prime_in = x_prime(rays_inside);
            y_prime_in = y_prime(rays_inside);
            
            d_sq = vial_radius_px^2 - x_prime_in.^2;
            y_enter = sqrt(max(0, d_sq)); 
            
            distance_traveled(rays_inside) = y_enter - y_prime_in;
        end
        
        attenuation = zeros(num_valid, 1);
        attenuation(rays_inside) = exp(-mu * distance_traveled(rays_inside));
        
        % Instantaneous slice intensity
        I_slice_valid = I0 .* attenuation;
        
        % Accumulate equivalent total dose factor (scaled)
        dose_valid = dose_valid + I_slice_valid .* integral_scale;
        
        % Keep unscaled structural shape for sequential stack
        slice_map = zeros(image_size, image_size);
        slice_map(vial_mask) = I_slice_valid;
        dose_stack(:, :, i) = slice_map;
    end
    
    dose_map(vial_mask) = dose_valid;
end
