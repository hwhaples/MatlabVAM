function save_sinogram_as_projection_sheets(sinogram, output_dir, options)
% SAVE_SINOGRAM_AS_PROJECTION_SHEETS  Convert a sinogram to individual
%   projection sheet images and save them as PNGs.
%
%   SAVE_SINOGRAM_AS_PROJECTION_SHEETS(sinogram, output_dir)
%   normalises the sinogram, then for each angle generates a rotated 2D
%   "sheet of light" image and saves it.
%
%   Name-Value Arguments:
%       output_resolution – [width, height] for final image canvas (default [])

    arguments
        sinogram          (:,:) double
        output_dir        (1,:) char
        options.output_resolution double = []
    end

    % Create output directory if it does not exist
    if ~isfolder(output_dir)
        mkdir(output_dir);
    end

    [num_projections, num_angles] = size(sinogram);
    image_size = num_projections;

    % Normalise the entire sinogram for consistent brightness
    max_val = max(sinogram(:));
    if max_val > 0
        sinogram_norm = sinogram / max_val;
    else
        sinogram_norm = sinogram;
    end

    % Generate angle list (endpoint=false equivalent)
    angles = linspace(0, 360, num_angles + 1);
    angles(end) = [];

    fprintf('Generating %d projection sheets...\n', num_angles);

    for i = 1:num_angles
        projection_1d = sinogram_norm(:, i);
        sheet_2d = generate_projection_sheet(projection_1d, angles(i), image_size);

        img_name = sprintf('proj_%04d.png', i);
        save_projection_sheet(sheet_2d, img_name, output_dir, ...
            output_resolution=options.output_resolution);
    end

    fprintf('Saved all %d projection sheets to ''%s''\n', num_angles, output_dir);
end
