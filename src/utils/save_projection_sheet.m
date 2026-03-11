function save_projection_sheet(slice_0_to_1, img_name, output_dir, options)
% SAVE_PROJECTION_SHEET  Save a single 2D projection "sheet of light" as a PNG.
%
%   SAVE_PROJECTION_SHEET(slice_0_to_1, img_name, output_dir)
%   converts the [0,1] normalised 2D array to uint8 and writes it as a
%   grayscale PNG.
%
%   Name-Value Arguments:
%       output_resolution – [width, height] to centre the image on a larger
%                           black canvas (default [], no resizing)

    arguments
        slice_0_to_1      (:,:) double
        img_name          (1,:) char
        output_dir        (1,:) char
        options.output_resolution double = []
    end

    save_path = fullfile(output_dir, img_name);

    % Convert to 8-bit
    slice_8bit = uint8(slice_0_to_1 * 255);

    % Optionally centre on a larger canvas
    if ~isempty(options.output_resolution)
        bg_w = options.output_resolution(1);
        bg_h = options.output_resolution(2);
        background = zeros(bg_h, bg_w, 'uint8');

        [slice_h, slice_w] = size(slice_8bit);
        offset_x = floor((bg_w - slice_w) / 2) + 1;
        offset_y = floor((bg_h - slice_h) / 2) + 1;

        % Paste the slice onto the background
        background(offset_y:offset_y+slice_h-1, offset_x:offset_x+slice_w-1) = slice_8bit;
        final_img = background;
    else
        final_img = slice_8bit;
    end

    imwrite(final_img, save_path);
end
