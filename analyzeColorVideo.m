function avgFliesOverTime = analyzeColorVideo(videoObj, videoName)
%% ========================================================================
%% DETACHED COLOR ANALYSIS ENGINE FUNCTION
%% ========================================================================
% Inputs:
%   videoObj  - VideoReader object containing the current color recording.
%   videoName - Video filename used for reporting and visualization.
%
% Output:
%   avgFliesOverTime - Mean number of detected flies per frame throughout
%                      the recording.
%% ========================================================================

    fprintf('Processing Color Video: %s...\n', videoName);
    
    % Ensure playback head starts at the beginning frame
    videoObj.CurrentTime = 0; 
    
   %% ========================================================================
    %% HEADLINE: DETECTION AND TRACKING PARAMETERS
    %% ========================================================================

    % Detection thresholds and tracking parameters. These values were
    % experimentally tuned for the color video recordings.
    minFlyArea = 40; 
    maxMovement = 75; 
    maxInvisible = 25; 
    borderPadding = 30; 
    stationaryDistThresh = 15; 
    showVisuals = true; 
    maxFramesToWatch = 75;
    minBlurryFlyArea = 10;
    motionThreshold = 20;
    
    % Initialize arrays for frame statistics and fly tracking history.
    
    flyCountPerFrame = []; 
    % historicalTracks stores completed fly trajectories.
    historicalTracks = struct('id', {}, 'startFrame', {}, 'endFrame', {}, ...
                              'startPos', {}, 'endPos', {}, 'maxDisplacement', {});
    % tracks stores flies that are currently being tracked.
    tracks = struct('id', {}, 'centroid', {},'area',{}, 'invisibleCount', {}, ...
                    'startFrame', {}, 'startPos', {}, 'maxDisplacement', {});
    
    previousGrayFrame = [];
    nextId = 1; 
    frameCount = 0;
    if showVisuals
        % Create a visualization window for debugging and algorithm validation.
        fig = figure('Name', sprintf('Tracking: %s', videoName), 'NumberTitle', 'off', 'Position', [100, 200, 1500, 500]);
    end
    
    %% ========================================================================
    %% HEADLINE: FRAMES PROCESSING STEP ENGINE
    %% ========================================================================
    while hasFrame(videoObj)
        currentFrame = readFrame(videoObj);
        frameCount = frameCount + 1;
        
        % Convert RGB to HSV color space
        hsvFrame = rgb2hsv(currentFrame);
        
        % Extract individual channels
        %For future work, H and S can be used.
        H = hsvFrame(:, :, 1);
        S = hsvFrame(:, :, 2);
        V = hsvFrame(:, :, 3);

       

        % ---Detect moving objects by comparing consecutive grayscale frames. ---

        % Convert to grayscale specifically for the motion mapping calculation
        grayFrame = rgb2gray(currentFrame);

        if isempty(previousGrayFrame)
            motionMask = false(size(grayFrame));
        else
            % Find pixels that changed from the last frame
            diffFrame = imabsdiff(grayFrame, previousGrayFrame);
            rawMotion = diffFrame > motionThreshold; 

            % Remove isolated noisy pixels while preserving moving objects.
            motionMask = bwareaopen(rawMotion, minBlurryFlyArea); 
        end
        previousGrayFrame = grayFrame;


        %% ========================================================================
        %% HEADLINE: INTENSITY-BASED FLY DETECTION
        %% ========================================================================
        maxBrightness = 0.25; 
        
        % --- % Detect dark fly candidates using adaptive and absolute thresholding on the HSV Value channel. ---

        % Absolute threshold captures very dark flies.
        bwAbsolute_Old = V < maxBrightness;
        % Adaptive threshold compensates for uneven illumination.
        T_Old = adaptthresh(V, 0.55, 'ForegroundPolarity', 'dark', 'NeighborhoodSize', [31 31]);
        bwAdaptive_Old = ~imbinarize(V, T_Old);
        
        % Combine both thresholding methods into a single intensity mask.
        intensityFrame = bwareaopen((bwAdaptive_Old | bwAbsolute_Old), minFlyArea);
        
        % Combine intensity-based and motion-based detections.
        combinedMask = intensityFrame | motionMask;
        
        % Improve object quality by filling holes and removing artifacts.
        cleanFrame_Old = imclose(combinedMask, strel('disk',3));
        cleanFrame_Old = imopen(cleanFrame_Old, strel('disk', 2));
        cleanFrame_Old = imfill(cleanFrame_Old, 'holes');
        cleanFrame_Old = imclearborder(cleanFrame_Old, 4);

        
        
       
        
        % Remove detections near the image borders to reduce edge artifacts.
        % Calculate 0.5% of the frame's specific height and width
        cleanFrame = cleanFrame_Old;
        [frameHeight, frameWidth] = size(V);
        deadZoneY = round(0.005 * frameHeight);
        deadZoneX = round(0.005 * frameWidth);
        
        % Ignore detections within the border exclusion zone.
        cleanFrame(1:deadZoneY, :) = 0;                 % Top
        cleanFrame(end-deadZoneY+1:end, :) = 0;         % Bottom
        cleanFrame(:, 1:deadZoneX) = 0;                 % Left
        cleanFrame(:, end-deadZoneX+1:end) = 0;         % Right
        
        
        %% ========================================================================
        %% HEADLINE: OBJECT FEATURE EXTRACTION
        %% ========================================================================
        % Group the white pixels into distinct "objects"
        cc = bwconncomp(cleanFrame);
        % Measure the properties of those objects
        props = regionprops(cc, 'Centroid', 'BoundingBox', 'Area', 'Eccentricity');
        
        % Pre-allocate arrays to hold the coordinates for this specific frame
        currentCentroids = zeros(length(props), 2);
        currentBBoxes = zeros(length(props), 4);
        validFlyCount = 0;
        
        % Maximum area expected for a single fly.
       
        maxFlyArea = 3000; 
        
        % Loop through all detected objects and filter them
        for i = 1:length(props)
            bbox = props(i).BoundingBox;
            width = bbox(3);
            height = bbox(4);
            
            % Retrieve shape measurements used for filtering.
            ecc = props(i).Eccentricity;
            area = props(i).Area;
            
            % Aspect Ratio Check: Flies aren't long thin lines
            aspectRatio = max(width, height) / min(width, height);
            
            % THE COMBINED FILTER:
            % 1. aspectRatio < 5 : Not stretched too thin
            % 2. ecc > 0.1         : Not a perfect circle (noise dot)
            % 3. ecc < 0.995        : Not a perfect line (edge artifact)
            % 4. area < maxFlyArea : Not a massive shadow clump
            if aspectRatio < 5.0 && ecc > 0.1 && ecc < 0.995 && area < maxFlyArea
                validFlyCount = validFlyCount + 1;
                currentCentroids(validFlyCount, :) = props(i).Centroid;
                currentBBoxes(validFlyCount, :) = props(i).BoundingBox;
            end
        end
        % Trim the arrays down to only the valid flies we kept
        currentCentroids = currentCentroids(1:validFlyCount, :);
        currentBBoxes = currentBBoxes(1:validFlyCount, :);
        
        
        % Create a visualization mask containing only objects that passed the
        % morphological filtering stage.        
        trackedMask = false(size(cleanFrame));
        if validFlyCount > 0
            % Reconstruct a binary mask containing only the objects accepted by the
            % morphological filters.
            trackedMask = ismember(labelmatrix(cc), find(aspectRatio < 5.0 & ecc > 0.1 & ecc < 0.995 & [props.Area] < maxFlyArea));
        end
       
        
        %% ========================================================================
        %% HEADLINE: TRACK ASSOCIATION USING COST MATRIX
        %% ========================================================================
        unassignedDetections = 1:validFlyCount; 
        unassignedTracks = 1:length(tracks); 
        
        if ~isempty(tracks) && ~isempty(currentCentroids)
            % Compute the distance between every existing track and every new detection.
            
            costMatrix = zeros(length(tracks), validFlyCount);
            for trkIdx = 1:length(tracks)
                for detIdx = 1:validFlyCount
                    dist = norm(tracks(trkIdx).centroid - currentCentroids(detIdx, :));
                    costMatrix(trkIdx, detIdx) = dist;
                end
            end
            
            % Greedily associate the closest detections until no valid matches remain.
            while true
                [minVal, minIdx] = min(costMatrix(:));
                if isempty(minVal) || minVal > maxMovement
                    break;
                end
                
                [trkIdx, detIdx] = ind2sub(size(costMatrix), minIdx);
                
                % Update the maximum displacement of the tracked fly.
                dispFromOrigin = norm(tracks(trkIdx).startPos - currentCentroids(detIdx, :));
                if dispFromOrigin > tracks(trkIdx).maxDisplacement
                    tracks(trkIdx).maxDisplacement = dispFromOrigin;
                end
                
                tracks(trkIdx).centroid = currentCentroids(detIdx,:);
                tracks(trkIdx).invisibleCount = 0; 
                
                unassignedTracks(unassignedTracks == trkIdx) = [];
                unassignedDetections(unassignedDetections == detIdx) = [];
                
                costMatrix(trkIdx, :) = inf;
                costMatrix(:, detIdx) = inf;
            end
        end
        
        % Update unmatched tracks and remove those that have been invisible for
        % too many consecutive frames.
        for i = unassignedTracks
            tracks(i).invisibleCount = tracks(i).invisibleCount + 1;
        end
        
        lostTrackIdx = [tracks.invisibleCount] > maxInvisible;
        deadTracks = tracks(lostTrackIdx);
        for d = 1:length(deadTracks)
            historyIdx = length(historicalTracks) + 1;
            historicalTracks(historyIdx).id = deadTracks(d).id;
            historicalTracks(historyIdx).startFrame = deadTracks(d).startFrame;
            historicalTracks(historyIdx).endFrame = frameCount - deadTracks(d).invisibleCount;
            historicalTracks(historyIdx).startPos = deadTracks(d).startPos;
            historicalTracks(historyIdx).endPos = deadTracks(d).centroid;
            historicalTracks(historyIdx).maxDisplacement = deadTracks(d).maxDisplacement;
        end
        tracks(lostTrackIdx) = [];
        
        for i = unassignedDetections
            % Create new tracks for unmatched detections.
            tracks(end+1) = struct(...
                                    'id',nextId,...
                                    'centroid',currentCentroids(i,:),...
                                    'area',0,... % Area is not required during color tracking.
                                    'invisibleCount',0,...
                                    'startFrame',frameCount,...
                                    'startPos',currentCentroids(i,:),...
                                    'maxDisplacement',0);
            nextId = nextId + 1; 
        end
        
        flyCountPerFrame(end+1) = validFlyCount;
        
        %% ========================================================================
        %% HEADLINE: LIVE VISUALIZATION STREAM
        %% ========================================================================
        if showVisuals
            % Limit visualization to the initial frames to reduce execution time.
            if frameCount <= maxFramesToWatch
                if ishandle(fig) 
                    % Panel 1: Original Video
                    subplot(1, 3, 1); 
                    imshow(currentFrame); 
                    title('1. Original RGB Video');
                    
                    % Panel 2: Motion Map
                    subplot(1, 3, 2);
                    imshow(motionMask);
                    title('2. Motion Map');

                    % Display the filtered fly mask together with the active tracking IDs.                                      
                    % Panel 3: Active Mask with Tracking IDs
                    subplot(1, 3, 3); 

                                       
                    imshow(labeloverlay(currentFrame, trackedMask, 'Transparency', 0.6)); 

                    hold on;
                    

                    for t = 1:length(tracks)
                        if tracks(t).invisibleCount == 0
                            plot(tracks(t).centroid(1), tracks(t).centroid(2), 'ro', 'MarkerSize', 4);
                            text(tracks(t).centroid(1) + 5, tracks(t).centroid(2), num2str(tracks(t).id), ...
                                'Color', 'cyan', 'FontSize', 8, 'FontWeight', 'bold');
                        end
                    end
                    hold off;
                    title(sprintf('3. Active Mask Current Flies: %d', validFlyCount));
                    drawnow;
                end
            elseif frameCount == maxFramesToWatch + 1
                if ishandle(fig)
                    close(fig);
                    fprintf('  Visuals hidden. Analyzing frame metrics over time...\n');
                end
            end
        end
    end
    
    if showVisuals && ishandle(fig)
        close(fig);
    end
    
    % Save all remaining active tracks before calculating summary statistics.
    for d = 1:length(tracks)
        historyIdx = length(historicalTracks) + 1;
        historicalTracks(historyIdx).id = tracks(d).id;
        historicalTracks(historyIdx).startFrame = tracks(d).startFrame;
        historicalTracks(historyIdx).endFrame = frameCount;
        historicalTracks(historyIdx).startPos = tracks(d).startPos;
        historicalTracks(historyIdx).endPos = tracks(d).centroid;
        historicalTracks(historyIdx).maxDisplacement = tracks(d).maxDisplacement;
    end

    %% ========================================================================
    %% HEADLINE: STATISTICAL METRICS SUMMARY COMPILATION
    %% ========================================================================
    % Retrieve the frame dimensions for boundary-crossing analysis.
    imgWidth = videoObj.Width;
    imgHeight = videoObj.Height;

    maxFliesConcurrent = max(flyCountPerFrame); 
    avgFliesOverTime = mean(flyCountPerFrame);
    % Count stationary flies and flies entering or leaving the field of view.
    stationaryCount = 0;
    boundaryCrossers = 0;

    for h = 1:length(historicalTracks)
        % Classify long-lived tracks with minimal movement as stationary flies.
        tSpan = historicalTracks(h).endFrame - historicalTracks(h).startFrame + 1;
        if tSpan >= (0.8*frameCount) && historicalTracks(h).maxDisplacement <= stationaryDistThresh
            stationaryCount = stationaryCount + 1;
        end

        sX = historicalTracks(h).startPos(1); sY = historicalTracks(h).startPos(2);
        eX = historicalTracks(h).endPos(1);   eY = historicalTracks(h).endPos(2);
        
        % Determine whether the fly appeared or disappeared near the image border.
        bornAtEdge = (sX <= borderPadding) || (sX >= imgWidth - borderPadding) || ...
            (sY <= borderPadding) || (sY >= imgHeight - borderPadding);
        diedAtEdge = (eX <= borderPadding) || (eX >= imgWidth - borderPadding) || ...
            (eY <= borderPadding) || (eY >= imgHeight - borderPadding);

        if (bornAtEdge || diedAtEdge) && historicalTracks(h).maxDisplacement > stationaryDistThresh
            boundaryCrossers = boundaryCrossers + 1;
        end
    end

    fprintf('Analysis Report for %s:\n', videoName);
    fprintf('  |--> Max Flies Present at Once (Peak Count): %d\n', maxFliesConcurrent);
    fprintf('  |--> Average Flies in Frame Over Time      : %.2f\n', avgFliesOverTime);
    fprintf('  |--> Permanently Stationary Flies          : %d\n', stationaryCount);
    fprintf('  |--> Total Edge/Limit Crossers (In/Out)    : %d\n', boundaryCrossers);
    fprintf('  |--> Total Frame Length                    : %d frames\n\n', frameCount);

    %% ========================================================================
    %% HEADLINE: FULL FRAME-BY-FRAME FLY COUNT GRAPH
    %% ========================================================================
    % Displays detected flies for every processed frame
    frameAxis = 1:length(flyCountPerFrame);
    figure('Name', ['Fly Count Per Frame - ' videoName], ...
        'NumberTitle', 'off');
    plot(frameAxis, flyCountPerFrame, '-', 'LineWidth', 1);
    xlabel('Frame Number');
    ylabel('Detected Flies');
    title(['Fly Count Per Frame - ' videoName]);
    ylim([0 inf]);
    grid on;

end