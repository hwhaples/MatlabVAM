%% Set up pathing
% Robust path setup for example script
scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(fileparts(scriptDir)); % parent/parent (src/examples -> root)

% Add src to path
addpath(fullfile(projectRoot, 'src'));
addpath(fullfile(projectRoot, 'src', 'optimizers'));
addpath(fullfile(projectRoot, 'src', 'utils'));

%% Running Optimization
% Load target image from static/
saveResults = false;
targetPath = fullfile(projectRoot, 'static', 'mit_logo.png');
target = imread(targetPath);
target = im2double(imcomplement(rgb2gray(target)));

% Run optimization
opt = OSMOOptimizer(target, 180, 50, dose_high=0.8, dose_low=0.6, padding_factor=0.2, calculate_metrics=true);
opt.run_optimization();
opt.plot_results();
opt.plot_dose_histogram();

% Save projection sheets
outputDir  = fullfile(projectRoot, 'output');
sheetsDir  = fullfile(outputDir, 'projection_sheets');

[sinogram, dose, result] = opt.get_results();

if saveResults
    save_results_2d(outputDir, target, sinogram, dose, result);
    save_sinogram_as_projection_sheets(sinogram, sheetsDir);
end