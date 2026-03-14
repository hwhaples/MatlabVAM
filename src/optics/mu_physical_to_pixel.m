function mu_px = mu_physical_to_pixel(mu_physical, vial_diameter_cm, vial_diameter_px)
    % MU_PHYSICAL_TO_PIXEL Converts physical attenuation coefficient to pixel units.
    %
    %   mu_px = mu_physical_to_pixel(mu_physical, vial_diameter_cm, vial_diameter_px)
    %
    % Inputs:
    %   mu_physical      - Attenuation coefficient in physical units (e.g., 1/cm)
    %   vial_diameter_cm - Physical diameter of the vial (e.g., cm)
    %   vial_diameter_px - Diameter of the vial in the image (pixels)
    %
    % Output:
    %   mu_px            - Attenuation coefficient in pixel-space units (1/pixel)
    
    mu_px = mu_physical * (vial_diameter_cm / vial_diameter_px);
end
