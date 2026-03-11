function summed_dose = reconstruct_dose_from_sheets(sheets_dir)
% RECONSTRUCT_DOSE_FROM_SHEETS  Load saved projection sheets and sum
%   them into a dose verification map.
%
%   summed_dose = RECONSTRUCT_DOSE_FROM_SHEETS(sheets_dir)
%   reads every PNG in sheets_dir, converts to double [0,1], sums them,
%   and normalises the result.

    arguments
        sheets_dir (1,:) char
    end

    files = dir(fullfile(sheets_dir, '*.png'));

    if isempty(files)
        warning('No projection sheets found in ''%s''.', sheets_dir);
        summed_dose = [];
        return
    end

    fprintf('Reconstructing dose map from %d sheets in ''%s''...\n', ...
        numel(files), sheets_dir);

    summed_dose = [];

    for k = 1:numel(files)
        img_path = fullfile(sheets_dir, files(k).name);
        slice_img = im2double(imread(img_path));

        if isempty(summed_dose)
            summed_dose = zeros(size(slice_img));
        end
        summed_dose = summed_dose + slice_img;
    end

    % Normalise
    max_val = max(summed_dose(:));
    if max_val > 0
        summed_dose = summed_dose / max_val;
    end

    fprintf('Dose map reconstruction complete.\n');
end
