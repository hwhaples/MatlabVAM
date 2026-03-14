classdef vam_2D
    % VAM_2D Static utilities for VAM image analysis and processing.
    %
    %   This class contains image and video processing helpers for
    %   Volumetric Additive Manufacturing workflows: LUT application,
    %   power summation, curing/dose video generation, and stack metrics.
    %
    %   For kinetic model evaluation and fitting, see:
    %       KineticModel  (abstract base class)
    %       TuKineticModel (Tu et al. concrete implementation)

    % IMAGE UTILITIES
    methods(Static)
        function apply_lut_to_directory(lut, input_dir, output_dir_suffix)
        %APPLY_LUT_TO_DIRECTORY Applies a lookup table to all images in a directory.
        %   apply_lut_to_directory(LUT, INPUT_DIR, OUTPUT_DIR_SUFFIX) processes all
        %   images ('.png', '.jpg', '.jpeg', '.tif', '.tiff', '.bmp') in the 
        %   specified INPUT_DIR. It applies the provided lookup table (LUT) to 
        %   each image and saves the resulting image to a new directory named
        %   [INPUT_DIR]_[OUTPUT_DIR_SUFFIX].
        %
        %   Parameters:
        %       lut               - A 256-element uint8 vector representing the lookup table.
        %       input_dir         - A string path to the directory containing original images.
        %       output_dir_suffix - A string to append to the input directory name to create
        %                           the output directory (e.g., '_lut').
        %
        %   Example:
        %       % First, create a sample LUT (e.g., an inverting LUT)
        %       my_lut = uint8(255:-1:0);
        %
        %       % Define the input directory (make sure it exists and has images)
        %       input_folder = 'C:\my_project\images_raw';
        %
        %       % Create some dummy images for the example if the folder is empty
        %       if ~exist(input_folder, 'dir'), mkdir(input_folder); end
        %       if isempty(dir(fullfile(input_folder, '*.png')))
        %           disp('Creating dummy images for demonstration...');
        %           imwrite(imread('cameraman.tif'), fullfile(input_folder, 'cameraman.png'));
        %           imwrite(imread('peppers.png'), fullfile(input_folder, 'peppers.png'));
        %       end
        %
        %       % Run the function. This will create a folder named 'images_raw_lut'
        %       % in the 'C:\my_project' directory.
        %       apply_lut_to_directory(my_lut, input_folder, 'lut');
        
        % --- Input Validation ---
        if nargin ~= 3
            error('This function requires exactly three arguments: lut, input_dir, output_dir_suffix');
        end
        if ~isa(lut, 'uint8') || numel(lut) ~= 256
            error('The LUT must be a 256-element uint8 vector.');
        end
        if ~(exist(input_dir, 'dir') == 7)
            error('Input directory "%s" does not exist or is not a valid path.', input_dir);
        end
        if ~ischar(output_dir_suffix)
            error('The output directory suffix must be a string.');
        end
        
        % --- Create Output Directory ---
        % Construct the output directory name by appending the suffix
        output_dir = [input_dir, '_', output_dir_suffix];
        
        if ~exist(output_dir, 'dir')
            fprintf('Output directory "%s" does not exist. Creating it...\n', output_dir);
            mkdir(output_dir);
        else
            fprintf('Output directory "%s" already exists. Files may be overwritten.\n', output_dir);
        end
        
        % --- Get List of Image Files ---
        % Define supported image extensions
        extensions = {'.png', '.jpg', '.jpeg', '.tif', '.tiff', '.bmp'};
        image_files = [];
        for i = 1:length(extensions)
            % dir() returns a struct array of files and folders
            image_files = [image_files; dir(fullfile(input_dir, ['*' extensions{i}]))];
        end
        
        if isempty(image_files)
            warning('No image files found in the specified directory: %s', input_dir);
            return;
        end
        
        fprintf('Found %d images to process.\n\n', length(image_files));
        
        % --- Process Each Image in a Loop ---
        for i = 1:length(image_files)
            % Construct full file paths for reading and writing
            current_filename = image_files(i).name;
            input_filepath = fullfile(input_dir, current_filename);
            output_filepath = fullfile(output_dir, current_filename);
            
            fprintf('Processing "%s"... ', current_filename);
            
            % Use a try-catch block to handle potential errors with individual files
            try
                % Read the image using imread
                original_image = imread(input_filepath);
                
                % Apply the LUT using intlut from the Image Processing Toolbox
                % Check if the image is RGB (3 dimensions) or grayscale (2 dimensions)
                if ndims(original_image) == 3 
                    % Apply LUT to each color channel separately
                    corrected_image_R = intlut(original_image(:,:,1), lut);
                    corrected_image_G = intlut(original_image(:,:,2), lut);
                    corrected_image_B = intlut(original_image(:,:,3), lut);
                    % Recombine the channels into a single RGB image
                    corrected_image = cat(3, corrected_image_R, corrected_image_G, corrected_image_B);
                elseif ndims(original_image) == 2 % Image is grayscale
                    corrected_image = intlut(original_image, lut);
                else
                    fprintf('Skipping. Image is not a standard grayscale or RGB image.\n');
                    continue; % Skip if not a standard 2D or 3D image
                end
                
                % Save the corrected image to the output directory
                imwrite(corrected_image, output_filepath);
                fprintf('Done.\n');
                
            catch ME
                % If an error occurs, report it and continue to the next file
                fprintf('Failed to process. Error: %s\n', ME.message);
            end
        end
        
        fprintf('\nAll images processed. Corrected images are saved in "%s".\n', output_dir);
        
        end

        function total_power_distribution = sum_image_power(image_dir, power_map, verbose)
        %SUM_IMAGE_POWER Reads all PNGs in a directory and sums their power output.
        %   total_power_distribution = sum_image_power(IMAGE_DIR, POWER_MAP)
        %   calculates the total power distribution from all .png images in the
        %   specified IMAGE_DIR.
        %
        %   Parameters:
        %       image_dir - A string path to the directory containing .png images.
        %       power_map - A 256-element vector where the index corresponds to a
        %                   pixel value (0-255) and the value is the corresponding
        %                   power/intensity. This should be a double or single vector.
        %       verbose   - If true, print out image read
        %
        %   Returns:
        %       total_power_distribution - A 2D matrix of class 'double' with the
        %                                  summed power values.
        
        % --- Input Validation ---
        if ~exist(image_dir, 'dir')
            error('Input directory "%s" does not exist.', image_dir);
        end
        if numel(power_map) ~= 256 || isempty(power_map)
            error('The power_map must be a 256-element vector.');
        end
        % Ensure map is a column vector for easier indexing if needed later
        if isrow(power_map)
            power_map = power_map';
        end
        
        % --- Get List of Image Files ---
        fprintf('Finding .png images in "%s"...\n', image_dir);
        image_files = dir(fullfile(image_dir, '*.png'));
        
        if isempty(image_files)
            error('No .png files found in the specified directory.');
        end
        fprintf('Found %d images to process.\n', length(image_files));
        
        % --- Initialize the Accumulator ---
        % Read the first image to get the dimensions
        try
            first_image = imread(fullfile(image_files(1).folder, image_files(1).name));
        catch ME
            error('Could not read the first image: %s', image_files(1).name);
            rethrow(ME);
        end
        
        [rows, cols, ~] = size(first_image);
        % Initialize with double precision to handle large sums
        total_power_distribution = zeros(rows, cols, 'double');
        fprintf('Images are %d x %d. Initialized accumulator.\n\n', rows, cols);
        
        % --- Loop, Convert, and Sum ---
        for i = 1:length(image_files)
            if verbose
                fprintf('Processing image %d/%d: %s\n', i, length(image_files), image_files(i).name);
            end
            
            % Read the current image
            current_image = imread(fullfile(image_files(i).folder, image_files(i).name));
            
            % Handle both grayscale and RGB images (by converting RGB to grayscale)
            if ndims(current_image) == 3
                current_image = rgb2gray(current_image);
            end
        
            % Convert pixel values (0-255) to power using the map.
            % Note: MATLAB uses 1-based indexing, so we add 1 to the pixel values.
            % We cast the image to double before adding to avoid uint8 overflow.
            power_image = power_map(double(current_image) + 1);
        
            % Add the power of the current image to the total
            total_power_distribution = total_power_distribution + power_image;
        end
        
        fprintf('\nProcessing complete.\n');
        
        end

        function generateCuringVideo(imageSetDir, powerMapPath, outputVideoPath, options)
            %generateCuringVideo Simulates a binary curing process and saves it as a video.
            %
            %   This function reads a sequence of images, applies a power lookup table
            %   to simulate energy dosage over time, and generates a video showing which
            %   pixels have crossed a curing energy threshold. The process is handled
            %   entirely in memory without displaying any figures for maximum performance.
            %
            %   SYNTAX:
            %      createCuringVideo(imageSetDir, powerMapPath, outputVideoPath)
            %      createCuringVideo(imageSetDir, powerMapPath, outputVideoPath, Name, Value)
            %
            %   INPUTS:
            %      imageSetDir      - (string) Path to the directory containing input PNG images.
            %      powerMapPath     - (string) Path to the .mat file containing the 'power_map' variable.
            %      outputVideoPath  - (string) Path to save the output MP4 video file.
            %
            %   OPTIONAL NAME-VALUE PAIRS:
            %      'DosageTarget'   - (double) Curing energy threshold. Default: 190.
            %      'TimePerFrame'   - (double) Exposure time per frame (in seconds). Default: 0.2.
            %      'FrameRate'      - (integer) Frame rate of the output video. Default: 10.
            %
            %   EXAMPLE:
            %      createCuringVideo('D:\images\set1', 'calibration_lut.mat', 'curing_sim.mp4', ...
            %                        'DosageTarget', 200, 'FrameRate', 30);
            
            % 1. Argument Validation and Setup
            arguments
                imageSetDir (1,:) char {mustBeFolder}
                powerMapPath (1,:) char {mustBeFile}
                outputVideoPath (1,:) char
                options.DosageTarget (1,1) double {mustBeNumeric, mustBePositive} = 190
                options.TimePerFrame (1,1) double {mustBeNumeric, mustBePositive} = 0.2
                options.FrameRate (1,1) double {mustBeInteger, mustBePositive} = 10
            end
            
            % Start timing and display info
            tic;
            fprintf('Starting binary curing simulation...\n');
            fprintf('  - Image Source: %s\n', imageSetDir);
            fprintf('  - Output Video: %s\n', outputVideoPath);
            
            % Load calibration data and find image files
            try
                lut = load(powerMapPath);
                power_map = lut.power_map; % Assumes the variable is named 'power_map'
            catch ME
                error('Failed to load power_map from %s. Error: %s', powerMapPath, ME.message);
            end
            
            imageFiles = dir(fullfile(imageSetDir, '*.png'));
            numImages = length(imageFiles);
            
            if numImages == 0
                error('No PNG images found in the specified directory: %s', imageSetDir);
            end
            
            % 2. Initialization
            % Get image dimensions and initialize accumulator
            firstImg = imread(fullfile(imageSetDir, imageFiles(1).name));
            [imgHeight, imgWidth] = size(firstImg);
            cumulativeDosage = zeros(imgHeight, imgWidth, 'double');
            
            % Create and open the video writer object
            videoWriter = VideoWriter(outputVideoPath, 'MPEG-4');
            videoWriter.FrameRate = options.FrameRate;
            open(videoWriter);
            
            fprintf('Processing %d frames...\n', numImages);
            
            % 3. Main Loop: Simulate Curing and Write Frame
            for i = 1:numImages
                % --- Perform Curing Calculation ---
                img = imread(fullfile(imageSetDir, imageFiles(i).name));
                powerImg = power_map(double(img) + 1); % +1 for 1-based MATLAB indexing
                cumulativeDosage = cumulativeDosage + powerImg;
                
                energyDosage = cumulativeDosage * options.TimePerFrame;
                curedImageLogical = (energyDosage > options.DosageTarget);
                
                % --- Manually Create Video Frame (No Figure Needed) ---
                % 1. Convert logical matrix to a grayscale image (0=black, 255=white)
                frameGray = uint8(curedImageLogical) * 255;
                
                % 2. Convert grayscale to a 3-channel RGB image required by writeVideo
                frameRGB = cat(3, frameGray, frameGray, frameGray);
                
                % 3. "Burn" the title text directly onto the image matrix
                titleText = sprintf('Curing Status: Frame %d of %d', i, numImages);
                frameRGB = insertText(frameRGB, [imgWidth/2, 20], titleText, ...
                    'FontSize', 18, 'TextColor', 'white', 'BoxColor', 'black', ...
                    'BoxOpacity', 0.6, 'AnchorPoint', 'CenterTop');
                    
                % 4. (Optional) Add a simple, manually-drawn color bar legend
                frameRGB = insertShape(frameRGB, 'FilledRectangle', [20, imgHeight-40, 50, 20], 'Color', 'black');
                frameRGB = insertShape(frameRGB, 'FilledRectangle', [75, imgHeight-40, 50, 20], 'Color', 'white');
                frameRGB = insertText(frameRGB, [45, imgHeight-55], 'Uncured', 'AnchorPoint', 'Center', 'BoxOpacity', 0, 'TextColor', 'white');
                frameRGB = insertText(frameRGB, [100, imgHeight-55], 'Cured', 'AnchorPoint', 'Center', 'BoxOpacity', 0, 'TextColor', 'white');
            
                % 5. Write the final frame to the video file
                writeVideo(videoWriter, frameRGB);
            
                % Display progress in the terminal without spamming
                if mod(i, floor(numImages/10)) == 0 || i == numImages
                    fprintf('  ...Progress: %.0f%%\n', (i/numImages)*100);
                end
            end
            
            % 4. Finalize and Clean Up
            close(videoWriter); % Finalize and save the video
            
            fprintf('Video creation complete: %s\n', outputVideoPath);
            fprintf('Total time elapsed: %.2f seconds.\n', toc);
            
            end
    
        function generateDoseVideo(imageSetDir, powerMapPath, outputVideoPath, options)
            %createDosageVideo Simulates and visualizes the cumulative energy dosage as a video.
            %
            %   This function reads a sequence of images, calculates the cumulative energy
            %   dosage over time, and generates a color video (heatmap) showing how the
            %   dosage builds up across the surface.
            %
            %   SYNTAX:
            %      createDosageVideo(imageSetDir, powerMapPath, outputVideoPath)
            %      createDosageVideo(imageSetDir, powerMapPath, outputVideoPath, Name, Value)
            %
            %   INPUTS:
            %      imageSetDir      - (string) Path to the directory containing input PNG images.
            %      powerMapPath     - (string) Path to the .mat file with the 'power_map' variable.
            %      outputVideoPath  - (string) Path to save the output MP4 video file.
            %
            %   OPTIONAL NAME-VALUE PAIRS:
            %      'MaxDosage'      - (double) The dosage value that will correspond to the top
            %                         of the color map. A good default is the curing target. Default: 190.
            %      'TimePerFrame'   - (double) Exposure time per frame (in seconds). Default: 0.2.
            %      'FrameRate'      - (integer) Frame rate of the output video. Default: 20.
            %      'Colormap'       - (string) Name of the colormap to use (e.g., 'jet', 'parula', 'hot'). Default: 'jet'.
            %
            %   EXAMPLE:
            %      createDosageVideo('D:\images\set1', 'calibration_lut.mat', 'dosage_video.mp4', ...
            %                        'MaxDosage', 200, 'FrameRate', 30);
            
            % 1. Argument Validation and Setup
            arguments
                imageSetDir (1,:) char {mustBeFolder}
                powerMapPath (1,:) char {mustBeFile}
                outputVideoPath (1,:) char
                options.MaxDosage (1,1) double {mustBeNumeric, mustBePositive} = 190
                options.TimePerFrame (1,1) double {mustBeNumeric, mustBePositive} = 0.2
                options.FrameRate (1,1) double {mustBeInteger, mustBePositive} = 20
                options.Colormap (1,:) char = 'jet'
            end
            
            % Start timing and display info
            tic;
            fprintf('Starting dosage accumulation video generation...\n');
            fprintf('  - Max Dosage for Colormap: %.1f\n', options.MaxDosage);
            fprintf('  - Colormap: %s\n', options.Colormap);
            
            % Load calibration data and find image files
            try
                lut = load(powerMapPath);
                power_map = lut.power_map;
            catch ME
                error('Failed to load power_map from %s. Error: %s', powerMapPath, ME.message);
            end
            
            imageFiles = dir(fullfile(imageSetDir, '*.png'));
            numImages = length(imageFiles);
            
            if numImages == 0
                error('No PNG images found in the specified directory: %s', imageSetDir);
            end
            
            % 2. Initialization
            % Get image dimensions and initialize accumulator
            firstImg = imread(fullfile(imageSetDir, imageFiles(1).name));
            [imgHeight, imgWidth] = size(firstImg);
            cumulativeDosage = zeros(imgHeight, imgWidth, 'double');
            
            % Create and open the video writer object
            videoWriter = VideoWriter(outputVideoPath, 'MPEG-4');
            videoWriter.FrameRate = options.FrameRate;
            open(videoWriter);
            
            % Define the colormap that will be used for the video
            cmap = colormap(options.Colormap);
            close(gcf); % colormap() opens a figure, close it immediately
            
            fprintf('Processing %d frames...\n', numImages);
            
            % 3. Main Loop: Simulate Dosage and Create Color Frames
            for i = 1:numImages
                % --- Perform Curing Calculation ---
                img = imread(fullfile(imageSetDir, imageFiles(i).name));
                powerImg = power_map(double(img) + 1);
                cumulativeDosage = cumulativeDosage + powerImg;
                energyDosage = cumulativeDosage * options.TimePerFrame;
                
                % --- Manually Create Video Frame ---
                % 1. Scale the dosage data to the range [0, 1] based on MaxDosage
                %    Values above MaxDosage are capped at 1 to prevent color wrapping.
                scaledDosage = mat2gray(energyDosage, [0, options.MaxDosage]);
                
                % 2. Convert the scaled grayscale data to a truecolor RGB image using the colormap
                frameRGB = ind2rgb(gray2ind(scaledDosage, 256), cmap);
                
                % 3. "Burn" the title text directly onto the image matrix
                titleText = sprintf('Cumulative Dosage: Frame %d of %d', i, numImages);
                frameRGB = insertText(frameRGB, [imgWidth/2, 20], titleText, ...
                    'FontSize', 18, 'TextColor', 'white', 'BoxColor', 'black', ...
                    'BoxOpacity', 0.6, 'AnchorPoint', 'CenterTop');
                    
                % 4. Write the final color frame to the video file
                writeVideo(videoWriter, frameRGB);
            
                % Display progress in the terminal
                if mod(i, floor(numImages/10)) == 0 || i == numImages
                    fprintf('  ...Progress: %.0f%%\n', (i/numImages)*100);
                end
            end
            
            % 4. Finalize and Clean Up
            close(videoWriter);
            
            fprintf('Video creation complete: %s\n', outputVideoPath);
            fprintf('Total time elapsed: %.2f seconds.\n', toc);
            
        end
    
        function [sum_I, sum_I_omega, n_img] = precompute_stack_metrics(image_dir, power_map, omega)
            % PRECOMPUTE_STACK_METRICS Compresses an image stack into
            % kinetic drivers. This replaces a need to iterate images

            img_files = dir(fullfile(image_dir, '*.png'));
            if isempty(img_files)
                error("No images found");
            end

            img = imread(fullfile(img_files(1).folder, img_files(1).name));
            [rows, cols, ~] = size(img);

            sum_I = zeros(rows, cols);
            sum_I_omega = zeros(rows, cols);

            n_img = length(img_files);
            for i = 1:n_img
                img = imread(fullfile(img_files(i).folder, img_files(i).name));
                if ndims(img) == 3
                    img = rgb2gray(img);
                end

                I_map = power_map(double(img) + 1);
                
                sum_I = sum_I + I_map;
                sum_I_omega = sum_I_omega + (I_map .^ omega);
            end
        end
       
    end
end