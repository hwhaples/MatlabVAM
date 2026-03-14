function [dose_map, vial_mask] = reconstruct_dose_beers_law(sinogram, theta, mu, vial_radius_px, image_size)
    % RECONSTRUCT_DOSE_BEERS_LAW Reconstructs 2D dose map using Beer-Lambert attenuation.
    %
    %   [dose_map, vial_mask] = reconstruct_dose_beers_law(sinogram, theta, mu, vial_radius_px, image_size)
    %
    % Inputs:
    %   sinogram       - [num_detectors x num_angles] projection data
    %   theta          - [1 x num_angles] projection angles in degrees
    %   mu             - Attenuation coefficient in pixel-space units (1/pixel)
    %   vial_radius_px - Radius of the circular vial domain (pixels)
    %   image_size     - Side length of the output square image (pixels)
    %
    % Outputs:
    %   dose_map       - [image_size x image_size] accumulated photodose map
    %   vial_mask      - Logical mask of the circular vial domain
    
    % Initialize dose map
    dose_map = zeros(image_size, image_size);
    
    % Match radon's coordinate system
    cx = floor((image_size + 1)/2);
    cy = floor((image_size + 1)/2);
    
    [X_grid, Y_grid] = meshgrid(1:image_size, 1:image_size);
    x = X_grid - cx;
    y = cy - Y_grid; % row 1 is top, so y is positive there
    
    % Create vial mask
    r_sq = x.^2 + y.^2;
    vial_mask = r_sq <= vial_radius_px^2;
    
    % Extract coordinates within the mask to speed up loop
    x_valid = x(vial_mask);
    y_valid = y(vial_mask);
    num_valid = length(x_valid);
    
    % Setup interpolation axes for the sinogram
    num_sensor_bins = size(sinogram, 1);
    sensor_center = floor((num_sensor_bins + 1)/2);
    sensor_x = (1:num_sensor_bins)' - sensor_center;
    
    % Pre-allocate flat dose array for valid pixels
    dose_valid = zeros(num_valid, 1);
    
    % Pre-compute angles once to save time in the loop
    cos_th = cosd(theta);
    sin_th = sind(theta);
    
    % Process each angle (rays are projected simultaneously per angle)
    for i = 1:length(theta)
        % Project coordinates to rotated frame
        % x_prime: corresponds to the sensor bin
        % y_prime: corresponds to position along the ray
        x_prime = x_valid .* cos_th(i) + y_valid .* sin_th(i);
        y_prime = -x_valid .* sin_th(i) + y_valid .* cos_th(i);
        
        % Interpolate sinogram to get incident intensity for each pixel
        % Pixels outside the sensor width receive 0 intensity
        I0 = interp1(sensor_x, sinogram(:, i), x_prime, 'linear', 0);
        
        % Calculate entry point for rays (they enter from +y_prime side)
        % y_enter = sqrt(R^2 - x_prime^2)
        % Only valid where x_prime^2 <= R^2 (inside the cylinder of rays)
        rays_inside = (x_prime.^2 <= vial_radius_px^2);
        
        distance_traveled = zeros(num_valid, 1);
        
        if any(rays_inside)
            x_prime_in = x_prime(rays_inside);
            y_prime_in = y_prime(rays_inside);
            
            % entry coordinate
            d_sq = vial_radius_px^2 - x_prime_in.^2;
            y_enter = sqrt(max(0, d_sq)); % protect against small negative reals
            
            % distance traveled into the vial
            distance_traveled(rays_inside) = y_enter - y_prime_in;
        end
        
        % Apply Beer's law attenuation
        attenuation = zeros(num_valid, 1);
        attenuation(rays_inside) = exp(-mu * distance_traveled(rays_inside));
        
        % Accumulate dose
        dose_valid = dose_valid + I0 .* attenuation;
    end
    
    % Reconstruct the 2D dose map
    dose_map(vial_mask) = dose_valid;
    
    % Scale similar to continuous integral
    dose_map = dose_map * (pi / length(theta));
end
