function E_z = linear_optics_model_1D(I_z, t_exp)
    % LINEAR_OPTICS_MODEL_1D  Linear photodosage model for 1D cure depth estimation.
    %
    %   Computes the deposited energy (photodose) along a depth-resolved
    %   intensity profile by assuming a linear relationship between
    %   intensity and exposure time:
    %
    %       E(z) = I(z) * t_exp
    %
    %   This is the simplest optical energy model and is useful for building
    %   Jacobs-style working curves where the critical energy E_c determines
    %   the cure depth. Pair with intensity_model_1D to get a full Beer's law
    %   photodosage model.
    %
    %   Args:
    %       I_z   : Intensity vector as a function of depth (mW/cm^2),
    %               typically from intensity_model_1D
    %       t_exp : Total exposure time (s)
    %
    %   Returns:
    %       E_z : Deposited energy as a function of depth (mJ/cm^2)
    %
    %   Example:
    %       [I_z, z] = intensity_model_1D(100, 2.5, 2, 500);
    %       E_z = linear_optics_model_1D(I_z, 5);
    %       plot(z, E_z);
    %       xlabel('Depth (cm)'); ylabel('Photodose (mJ/cm^2)');

    E_z = I_z .* t_exp;
end
