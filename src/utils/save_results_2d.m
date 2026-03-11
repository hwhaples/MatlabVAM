function save_results_2d(output_dir, target, sinogram, dose, result)
% SAVE_RESULTS_2D  Save the primary results of a 2D optimisation run.
%
%   SAVE_RESULTS_2D(output_dir, target, sinogram, dose, result)
%   writes the target, sinogram, and thresholded result as grayscale PNGs
%   and saves the dose map + sinogram in a .mat file.
%
%   Files created:
%       target.png          – original target image
%       final_sinogram.png  – optimised sinogram
%       final_result.png    – binarised result
%       final_dose.mat      – contains 'dose' and 'sinogram' variables

    arguments
        output_dir (1,:) char
        target     (:,:) double
        sinogram   (:,:) double
        dose       (:,:) double
        result     (:,:) double
    end

    if ~isfolder(output_dir)
        mkdir(output_dir);
    end

    fprintf('Saving results to %s...\n', output_dir);

    % Normalise to [0, 1] for image saving
    write_normalised = @(img, name) imwrite( ...
        uint8(img / max(max(img(:)), eps) * 255), ...
        fullfile(output_dir, name));

    write_normalised(target,   'target.png');
    write_normalised(sinogram, 'final_sinogram.png');
    write_normalised(result,   'final_result.png');

    % Save numerical data
    save(fullfile(output_dir, 'final_dose.mat'), 'dose', 'sinogram');

    fprintf('Primary results saved.\n');
end
