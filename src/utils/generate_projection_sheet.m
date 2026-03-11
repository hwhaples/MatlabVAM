function sheet = generate_projection_sheet(projection_1d, angle, img_size, options)
% GENERATE_PROJECTION_SHEET  Create a 2D "sheet of light" from a 1D projection.
%
%   sheet = GENERATE_PROJECTION_SHEET(projection_1d, angle, img_size)
%   tiles the 1D projection vector into a square image of side img_size,
%   then rotates it by the given angle.
%
%   Name-Value Arguments:
%       beers  – 2D absorber map applied element-wise (default [])
%       rotate – if false, skip rotation (default true)
%
%   Returns:
%       sheet – img_size-by-img_size double array in [0, 1]

    arguments
        projection_1d (:,1) double
        angle         (1,1) double
        img_size      (1,1) double
        options.beers  double = []
        options.rotate (1,1) logical = true
    end

    % Tile the 1D projection into a 2D sheet
    sheet = repmat(projection_1d', img_size, 1);

    % Apply Beer-Lambert absorber map if provided
    if ~isempty(options.beers)
        sheet = sheet .* options.beers;
    end

    % Rotate to the corresponding projection angle
    if options.rotate
        sheet = imrotate(sheet, angle, 'bilinear', 'crop');
    end

    % Clamp to [0, 1]
    sheet = max(0, min(1, sheet));
end
