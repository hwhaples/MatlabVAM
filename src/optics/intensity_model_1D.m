function [I_z, z] = intensity_model_1D(I0, mu, depth_max, N)
    % INTENSITY_MODEL_1D  Beer-Lambert 1D intensity attenuation model.
    %
    %   Estimates the attenuation of light intensity as it passes through a
    %   non-scattering absorbing medium, using the Beer-Lambert law:
    %
    %       I(z) = I0 * exp(-mu * z)
    %
    %   Args:
    %       I0        : Surface intensity (mW/cm^2)
    %       mu        : Attenuation coefficient (1/cm)
    %       depth_max : Maximum depth to simulate (cm)
    %       N         : Number of spatial sample points
    %
    %   Returns:
    %       I_z : Intensity vector as a function of depth (mW/cm^2)
    %       z   : Depth vector (cm), linearly spaced [0, depth_max]
    %
    %   Example:
    %       [I_z, z] = intensity_model_1D(100, 2.5, 2, 500);
    %       plot(z, I_z);
    %       xlabel('Depth (cm)'); ylabel('Intensity (mW/cm^2)');

    z   = linspace(0, depth_max, N);
    I_z = I0 * exp(-mu * z);
end
