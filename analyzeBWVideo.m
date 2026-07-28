function avgFliesOverTime = analyzeBWVideo(videoObj, videoName)
%% ========================================================================
%% HEADLINE: DETACHED B&W ANALYSIS ENGINE FUNCTION
%% ========================================================================
% Inputs:
%   videoObj  - VideoReader object containing the current recording.
%   videoName - Video filename used for reporting and visualization.
%
% Output:
%   avgFliesOverTime - Mean number of detected flies per frame throughout the recording.
%                     
%% ========================================================================

    fprintf('Processing B&W Video: %s...\n', videoName);
    
    % Ensure playback head starts at the beginning frame
    videoObj.CurrentTime = 0; 
    imgWidth = videoObj.Width;
    imgHeight = videoObj.Height;
    
    %% ========================================================================
    %% %% HEADLINE: DETECTION AND TRACKING PARAMETERS
    %% ========================================================================
    % Detection thresholds and tracking parameters. These values were
    % experimentally tuned to improve robustness for this dataset.
    minFlyArea = 40;
    minBlurryFlyArea = 10;
    motionThreshold = 20; 
    maxMovement = 40; 
    maxInvisible = 15; 
    borderPadding = 30; 
    stationaryDistThresh = 15; 
    showVisuals = true; 
    maxFramesToWatch = 70;
    deadZone = 5; 
    
    % Initialize arrays for frame statistics and fly tracking history.
    flyCountPerFrame = []; 
    % historicalTracks stores completed fly trajectories for the final statistical analysis
    historicalTracks = struct('id', {}, 'startFrame', {}, 'endFrame', {}, ...
                              'startPos', {}, 'endPos', {}, 'maxDisplacement', {});
    % tracks contains flies that are currently being tracked.
    tracks = struct('id', {}, 'centroid', {},'area',{}, 'invisibleCount', {}, ...
                    'startFrame', {}, 'startPos', {}, 'maxDisplacement', {});
    
    nextId = 1; 
    frameCount = 0;
    previousGrayFrame = []; 
    
    % Create a visualization window for debugging and validation.
    if showVisuals
        fig = figure('Name', sprintf('Tracking: %s', videoName), 'NumberTitle', 'off');
    end
    
    %% ========================================================================
    %% HEADLINE: FRAMES PROCESSING STEP ENGINE
    %% ========================================================================
    while hasFrame(videoObj)
        currentFrame = readFrame(videoObj);
        frameCount = frameCount + 1;
        % Convert the current frame to grayscale for image processing.
        grayFrame = rgb2gray(currentFrame);

        % Detect moving objects by comparing the current frame with the previous frame.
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
        
          

        % ---Detect dark fly-shaped regions using adaptive and absolute thresholding.--- 
        
        % Adaptive threshold compensates for uneven illumination.
        T = adaptthresh(grayFrame, 0.55, 'ForegroundPolarity', 'dark', 'NeighborhoodSize', [31 31]);
        bwAdaptive = ~imbinarize(grayFrame, T);
        % Absolute threshold captures very dark flies regardless of local lighting.
        bwAbsolute = grayFrame < 75; 

        % Combine both thresholding methods into a single intensity mask.
        intensityFrame = bwAdaptive | bwAbsolute;
        intensityFrame = bwareaopen(intensityFrame, minFlyArea);
        % Combine motion-based and intensity-based detections into one binary mask.
        % A pixel is considered part of a fly if it satisfies either detection criterion.
        combinedMask = intensityFrame | motionMask; 

        % Remove small artifacts and improve object connectivity.
        cleanFrame = imclose(combinedMask, strel('disk',2));
        cleanFrame = imfill(cleanFrame, 'holes');
        cleanFrame = imclearborder(cleanFrame, 4);

        % Ignore detections near the image borders to reduce false positives.
        cleanFrame(1:deadZone, :) = 0;                 
        cleanFrame(end-deadZone+1:end, :) = 0;         
        cleanFrame(:, 1:deadZone) = 0;                 
        cleanFrame(:, end-deadZone+1:end) = 0;         

        % Identify connected components representing individual flies.
                
        cc = bwconncomp(cleanFrame);
        numFlies = cc.NumObjects;
        % Measure the centroid and area of each detected fly.
        props = regionprops(cc, 'Centroid', 'Area');
        currentCentroids = cat(1, props.Centroid);
        
       
        
        unassignedDetections = 1:numFlies; 
        unassignedTracks = 1:length(tracks); 
        
        %% ========================================================================
        %% HEADLINE: TRACK ASSOCIATION USING COST MATRIX
        %% ========================================================================
        if ~isempty(tracks) && ~isempty(currentCentroids)
            % Compute the distance between every existing track and every new detection
            costMatrix = zeros(length(tracks), numFlies);
            for trkIdx = 1:length(tracks)
                for detIdx = 1:numFlies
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
                % Update the maximum displacement of this tracked fly.
                dispFromOrigin = norm(tracks(trkIdx).startPos - currentCentroids(detIdx, :));
                if dispFromOrigin > tracks(trkIdx).maxDisplacement
                    tracks(trkIdx).maxDisplacement = dispFromOrigin;
                end
                
                tracks(trkIdx).centroid = currentCentroids(detIdx,:);
                tracks(trkIdx).area = props(detIdx).Area;
                tracks(trkIdx).invisibleCount = 0; 
                
                unassignedTracks(unassignedTracks == trkIdx) = [];
                unassignedDetections(unassignedDetections == detIdx) = [];
                
                costMatrix(trkIdx, :) = inf;
                costMatrix(:, detIdx) = inf;
            end
        end
        
        % Update unmatched tracks and remove those that have disappeared
        % for too many consecutive frames.
        for i = unassignedTracks
            tracks(i).invisibleCount = tracks(i).invisibleCount + 1;
        end
        
        lostTrackIdx = [tracks.invisibleCount] > maxInvisible;
        % Save completed tracks before deleting them from active tracking.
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
            % Create a new track for each unmatched detection.
            tracks(end+1) = struct(...
                                    'id',nextId,...
                                    'centroid',currentCentroids(i,:),...
                                    'area',props(i).Area,...
                                    'invisibleCount',0,...
                                    'startFrame',frameCount,...
                                    'startPos',currentCentroids(i,:),...
                                    'maxDisplacement',0);
            nextId = nextId + 1; 
        end
        % Store the fly count for the current frame.
        flyCountPerFrame(end+1) = numFlies;
        
        %% ========================================================================
        %% HEADLINE: LIVE VISUALIZATION STREAM
        %% ========================================================================
        if showVisuals
            % Limit visualization to the first frames to reduce execution time while
            % still allowing verification of the detection algorithm.
            if frameCount <= maxFramesToWatch
                if ishandle(fig) 
                    subplot(1, 3, 1); imshow(grayFrame); title('1. Grayscale');
                    subplot(1, 3, 2); imshow(motionMask); title('2. Motion Map');
                    subplot(1, 3, 3); 
                    imshow(labeloverlay(currentFrame, cleanFrame, 'Transparency', 0.6)); 
                    hold on;
                    
                    for t = 1:length(tracks)
                        if tracks(t).invisibleCount == 0
                            plot(tracks(t).centroid(1), tracks(t).centroid(2), 'ro', 'MarkerSize', 4);
                            text(tracks(t).centroid(1) + 5, tracks(t).centroid(2), num2str(tracks(t).id), ...
                                'Color', 'cyan', 'FontSize', 8, 'FontWeight', 'bold');
                        end
                    end
                    hold off;
                    title(sprintf('Current Flies: %d', numFlies));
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
    maxFliesConcurrent = max(flyCountPerFrame); 
    avgFliesOverTime = mean(flyCountPerFrame);  

    % Count flies that remained nearly stationary throughout the recording and
    % flies that entered or exited through the image boundaries.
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


% Plot the detected fly count throughout the recording.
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