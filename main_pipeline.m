%% ========================================================================
%% MAIN PIPELINE CONTROL CENTER
%% ========================================================================
% Main script for the fly-counting project.
% Responsibilities:
%   1. Select the folder containing recorded videos.
%   2. Load and sort the videos chronologically.
%   3. Classify each video as Black & White or Color.
%   4. Call the appropriate analysis function.
%   5. Plot long-term fly population trends.
%% ========================================================================

clear;
clc;
close all;

% Prompt the user to select the folder containing the recorded videos.
videoDir = uigetdir('C:\Users\shaim\OneDrive\שולחן העבודה\קורסים\שנה ד\פרוייקט גמר\הקלטות\','C:\Users\shaim\OneDrive\שולחן העבודה\קורסים\שנה ד\פרוייקט גמר\הקלטות');
if videoDir == 0
    disp('Folder selection was canceled by user. Exiting script.');
    % Exit the program if the user cancels the folder selection.
    return;
end
% Search the selected directory for all MP4 video files.
FilePattern = fullfile(videoDir,'*.mp4');
videoFiles = dir(FilePattern);

%% ========================================================================
%% HEADLINE: VIDEO CATEGORIZATION AND SORTING
%% ========================================================================
if isempty(videoFiles)
    fprintf('no video files found in %s\n',videoDir);
    return;
else
    [~,sortIndex] = sort([videoFiles.datenum]);
    % Sort videos according to their recording date.
    videoFiles = videoFiles(sortIndex);
    numVideos = length(videoFiles);
    fprintf('found %d video(s). Sorting by date and color, and Analyzing.\n\n', numVideos);
    % Preallocate storage for video objects and their detected types.
    v = cell(1, numVideos);         
    videoTypes = cell(1, numVideos); 
    
    for k = 1:numVideos
        % Open the current video and read its first frame.
        fullPath = fullfile(videoFiles(k).folder, videoFiles(k).name);
        v{k} = VideoReader(fullPath);
        fps = v{k}.FrameRate;
        firstFrame = readFrame(v{k});
        v{k}.CurrentTime = 0; 

        % Determine whether the recording is a true color video or effectively
        % grayscale by measuring color differences in the first frame.
        if size(firstFrame, 3) == 3
            R = double(firstFrame(:, :, 1));
            G = double(firstFrame(:, :, 2));
            B = double(firstFrame(:, :, 3));
            pixelNoiseThreshold = 5; 
            % Ignore very small RGB differences by 5 pixels.
            %
            % Identify pixels whose RGB channels differ enough to be considered colored
            isColoredPixel = (abs(R(:) - G(:)) > pixelNoiseThreshold) | ...
                (abs(R(:) - B(:)) > pixelNoiseThreshold) | ...
                (abs(G(:) - B(:)) > pixelNoiseThreshold);
            colorPixelCount = sum(isColoredPixel);
            totalPixels = numel(R); 
            % Calculate the percentage of colored pixels in the frame.
            colorPercentage = (colorPixelCount / totalPixels) * 100;
            % Classify the recording according to the percentage of colored pixels.
            if colorPercentage > 0.1
                videoTypes{k} = 'Color';
            else
                videoTypes{k} = 'Black & White';
            end
        else
            videoTypes{k} = 'Black & White';
        end
        fprintf('File %d/%d: %s  | Type: %s | Duration: %.2f sec| FPS: %.2f\n', ...
            k, numVideos, videoFiles(k).name, videoTypes{k}, v{k}.Duration, v{k}.FrameRate);
    end
    fprintf('\nAll files successfully read and categorized!\n');
end




%% ========================================================================
%% HEADLINE: MODULAR BLACK & WHITE EXECUTION LOOP
%% ========================================================================
fprintf('\n--- Starting Black & White Video Analysis ---\n');
busiestVideoScores = zeros(1, length(v));
%% ========================================================================
%% HEADLINE: VIDEO TIMELINE DATA STORAGE
%% ========================================================================
% Initialize arrays used for storing fly-count statistics and recording
% dates for the final population trend analysis.

averageFlyCounts = zeros(1, length(v));
videoDates = [videoFiles.datenum];


% Scale factors that estimate the fly population in the full breeding cage
% based on the camera field of view used for each recording type.
multiplierBW = 100 / 2.15;    
multiplierColor = 100 / 6.50;  
%%

% Process each video using the analysis function that matches its type.
for k = 1:length(v)
    if strcmp(videoTypes{k}, 'Black & White')
    % Analyze the Black & White recording.
    averageFlyCounts(k) = analyzeBWVideo(v{k}, videoFiles(k).name);
    averageFlyCounts(k) = averageFlyCounts(k) * multiplierBW; % Scale the measured fly count to estimate the entire breeding cage.
    busiestVideoScores(k) = averageFlyCounts(k);

    else

    fprintf('Analyzing %s (Identified as %s)\n', ...
            videoFiles(k).name, videoTypes{k});

    averageFlyCounts(k) = analyzeColorVideo(v{k}, videoFiles(k).name);
    averageFlyCounts(k) = averageFlyCounts(k) * multiplierColor; % Scale the measured fly count to estimate the entire breeding cage.
    busiestVideoScores(k) = averageFlyCounts(k);

    end
end
fprintf('--- Analysis Complete ---\n');

%% ========================================================================
%% HEADLINE: LONG-TERM FLY POPULATION TIMELINE
%% ========================================================================
% Plots average fly count for each recorded video date


% Separate the recorded data based on video type classification
bwIndices = strcmp(videoTypes, 'Black & White');
colorIndices = strcmp(videoTypes, 'Color');

% Isolate B&W data
bwDates = videoDates(bwIndices);
bwCounts = averageFlyCounts(bwIndices);

% Isolate Color data
colorDates = videoDates(colorIndices);
colorCounts = averageFlyCounts(colorIndices);

%% --- GRAPH 1: BLACK & WHITE VIDEOS ---
if any(bwIndices)
    figure('Name', 'Average Fly Count - Black & White')
    % Plot the measured fly counts for Black & White recordings.
    plot(datetime(bwDates, 'ConvertFrom', 'datenum'), bwCounts, ...
        'o', 'LineWidth', 2);
    xlabel('Recording Date');
    ylabel('Average Flies Per Video (Scaled)');
    title('Fly Population Across Recording Dates (Black & White)');
    grid on; hold on;

    % Fit a log-normal curve to visualize the long-term population trend.
    minDateBW = min(bwDates);
    % Convert recording dates into elapsed days for curve fitting.
    numericDaysBW = bwDates - minDateBW + 1;
    try
        % Define the log-normal model used for trend estimation.
        logNormalEq = fittype('A * exp(-(log(x) - mu)^2 / (2*sigma^2))', ...
            'independent', 'x', 'dependent', 'y');
        opts = fitoptions('Method', 'NonlinearLeastSquares');
        % Provide initial parameter estimates to improve convergence.
        opts.StartPoint = [max(bwCounts), log(mean(numericDaysBW)), 0.5]; 

        logFitBW = fit(numericDaysBW(:), bwCounts(:), logNormalEq, opts);
        % Generate a smooth curve for visualization.
        xSmoothBW = linspace(0.1, max(numericDaysBW) + 2, 100); 
        yFitBW = logFitBW(xSmoothBW);
        realDatesSmoothBW = datetime(xSmoothBW + minDateBW - 1, 'ConvertFrom', 'datenum');

        plot(realDatesSmoothBW, yFitBW, '-', 'LineWidth', 2, 'DisplayName', 'Log-Normal Fit');
        legend('Measured Counts (B&W)', 'Log-Normal Fit', 'Location', 'best');
    catch
        disp('Notice: Curve Fitting Toolbox missing or insufficient B&W data for curve.');
    end
    hold off;   % Release the figure
end
%% --- GRAPH 2: COLOR VIDEOS ---
if any(colorIndices)
    figure('Name', 'Average Fly Count - Color');

    % Plot the measured fly counts for Color recordings.
    plot(datetime(colorDates, 'ConvertFrom', 'datenum'), colorCounts, ...
        'bo', 'LineWidth', 2, 'MarkerFaceColor', 'b');
    xlabel('Recording Date');
    ylabel('Average Flies Per Video (Scaled)');
    title('Fly Population Across Recording Dates (Color)');
    grid on; hold on;

    % Fit a log-normal curve to visualize the long-term population trend.
    minDateColor = min(colorDates);
    % Convert recording dates into elapsed days for curve fitting.
    numericDaysColor = colorDates - minDateColor + 1;

    try
        logNormalEq = fittype('A * exp(-(log(x) - mu)^2 / (2*sigma^2))', ...
            'independent', 'x', 'dependent', 'y');
        opts = fitoptions('Method', 'NonlinearLeastSquares');
         % Provide initial parameter estimates to improve convergence.
        opts.StartPoint = [max(colorCounts), log(mean(numericDaysColor)), 0.5]; 

        logFitColor = fit(numericDaysColor(:), colorCounts(:), logNormalEq, opts);
        % Generate a smooth curve for visualization.
        xSmoothColor = linspace(0.1, max(numericDaysColor) + 2, 100); 
        yFitColor = logFitColor(xSmoothColor);
        realDatesSmoothColor = datetime(xSmoothColor + minDateColor - 1, 'ConvertFrom', 'datenum');

        plot(realDatesSmoothColor, yFitColor, 'b-', 'LineWidth', 2, 'DisplayName', 'Log-Normal Fit');
        legend('Measured Counts (Color)', 'Log-Normal Fit', 'Location', 'best');
    catch
        disp('Notice: Curve Fitting Toolbox missing or insufficient Color data for curve.');
    end
    hold off;   % Release the figure
end
%Main ending point.








    
    
    
    
    