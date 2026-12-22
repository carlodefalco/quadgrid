clear;
close all;

% -------------------------------------------------------------------------
% Animated comparison of three dam-break runs from CSV snapshots, together
% with the analytical (Ritter) solution evaluated at each plotted time.
% Snapshot files are expected as: nc_particles_<time>s.csv
% -------------------------------------------------------------------------

folder1 = '/home/leonsalvu/Tesi/quadgrid/MPM_Splines/sim_dambreak_gr3_metodo_nuovo/';
% folder2 = '/home/leonsalvu/Tesi/quadgrid/MPM_Splines';
folder3 = '/home/leonsalvu/Tesi/quadgrid/MPM_Splines/sim_dambreak_gr3_metodo_vecchio/';

pattern = 'nc_particles_*ms.csv';

% Frame controls
frameStride = 1;      % 1 = use all available snapshots, 2 = every second snapshot
pointStride = 1;      % 1 = plot all particles, >1 = decimate points for speed
pauseSeconds = 0.8;  % small pause for smoother visual evolution

% Particle selection
% true = plot only the central column of particles: the particles whose initial
% y is the largest one below mid-domain (picked in the first snapshot of each
% run and then followed through the 'label' column, so drift in y is harmless).
% false = plot all particles (side view).
centralColumnOnly = true;

% Optional video recording
saveVideo = true;
videoName = 'dambreak_gr3_different_height_update.mp4';
videoFPS  = 0.9;
videoSize = [1920 1080];  % [width height] in pixels for recorded frames

% Performance options
preloadAllFrames = true;   % true = smoother playback (reads all frames once)
useMatCache      = false;   % true = reuse parsed frames on next runs
cacheFile        = 'dambreak_compare_cache.mat';
timeTolerance    = 0.05;   % [s] match frames only if |t1 - t2| <= tolerance (< 0.25)

% Analytical (Ritter) dam-break solution, evaluated at the time of the first run
hl = 5;                    % [m] initial water height upstream of the dam
x0 = 50;                   % [m] dam position
L  = 100;                  % [m] domain length (the curve is drawn on [0, L])
g  = 9.81;                 % [m/s^2] gravity
nRitter = 250;             % number of points of the analytical curve
ritterY = 0;               % y-plane where the curve is drawn (inside ylim, in front of the particles for view(0,0))





% Discover snapshots by embedded time and pair them with a tolerance.
[times1, files1] = listSnapshotsByTime(folder1, pattern);
% [times2, files2] = listSnapshotsByTime(folder2, pattern);
[times3, files3] = listSnapshotsByTime(folder3, pattern);
% [pairTimes1, pairFiles1, pairTimes2, pairFiles2, pairTimes3, pairFiles3] = pairThreeByTimeTolerance(times1, files1, times2, files2, times3, files3, timeTolerance);
[pairTimes1, pairFiles1, pairTimes3, pairFiles3] = pairByTimeTolerance(times1, files1, times3, files3, timeTolerance);

if isempty(pairFiles1)
	error('No time-matched snapshots found. Check CSV metadata or adjust timeTolerance.');
end

pairSel = 1:frameStride:numel(pairFiles1);
pairTimes1 = pairTimes1(pairSel);
pairFiles1 = pairFiles1(pairSel);
% pairTimes2 = pairTimes2(pairSel);
% pairFiles2 = pairFiles2(pairSel);
pairTimes3 = pairTimes3(pairSel);
pairFiles3 = pairFiles3(pairSel);

% Build import options once and read only needed columns [1,2,23]
sampleFile1 = pairFiles1{1};
% sampleFile2 = pairFiles2{1};
sampleFile3 = pairFiles3{1};

opts1 = detectImportOptions(sampleFile1);
opts1.SelectedVariableNames = opts1.VariableNames([1 2 23]);

% opts2 = detectImportOptions(sampleFile2);
% opts2.SelectedVariableNames = opts2.VariableNames([1 2 23]);

opts3 = detectImportOptions(sampleFile3);
opts3.SelectedVariableNames = opts3.VariableNames([1 2 23]);

% Labels of the particles to plot (empty = all particles)
keepLabels1 = [];
% keepLabels2 = [];
keepLabels3 = [];
if centralColumnOnly
	opts1 = addLabelColumn(opts1);
	% opts2 = addLabelColumn(opts2);
	opts3 = addLabelColumn(opts3);
	keepLabels1 = centralColumnLabels(files1{1}, times1(1), opts1);
	% keepLabels2 = centralColumnLabels(files2{1}, times2(1), opts2);
	keepLabels3 = centralColumnLabels(files3{1}, times3(1), opts3);
end

nFrames = numel(pairFiles1);
frames1 = {};
% frames2 = {};
frames3 = {};
frameTimes1 = nan(nFrames, 1);
% frameTimes2 = nan(nFrames, 1);
frameTimes3 = nan(nFrames, 1);

if preloadAllFrames
	cacheLoaded = false;

	if useMatCache && isfile(cacheFile)
		% S = load(cacheFile, 'frames1', 'frames2', 'frames3', 'cachedPairFiles1', 'cachedPairFiles2', 'cachedPairFiles3', 'cachedPairTimes1', 'cachedPairTimes2', 'cachedPairTimes3', 'cachedTolerance', 'cachedPointStride', 'cachedFolders', 'frameTimes1', 'frameTimes2', 'frameTimes3');
		S = load(cacheFile, 'frames1', 'frames3', 'cachedPairFiles1', 'cachedPairFiles3', 'cachedPairTimes1', 'cachedPairTimes3', 'cachedTolerance', 'cachedPointStride', 'cachedFolders', 'frameTimes1', 'frameTimes3', 'cachedColumnOnly');
		% if isfield(S, 'cachedPairFiles1') && isfield(S, 'cachedPairFiles2') && isfield(S, 'cachedPairFiles3') && ...
		% 	 isfield(S, 'cachedPairTimes1') && isfield(S, 'cachedPairTimes2') && isfield(S, 'cachedPairTimes3') && ...
		% 	 isfield(S, 'cachedTolerance') && isfield(S, 'cachedPointStride') && isfield(S, 'cachedFolders') && ...
		% 	 isequal(S.cachedPairFiles1, pairFiles1) && ...
		% 	 isequal(S.cachedPairFiles2, pairFiles2) && ...
		% 	 isequal(S.cachedPairFiles3, pairFiles3) && ...
		% 	 isequal(S.cachedPairTimes1, pairTimes1) && ...
		% 	 isequal(S.cachedPairTimes2, pairTimes2) && ...
		% 	 isequal(S.cachedPairTimes3, pairTimes3) && ...
		% 	 isequal(S.cachedTolerance, timeTolerance) && ...
		% 	 isequal(S.cachedPointStride, pointStride) && ...
		% 	 isequal(S.cachedFolders, {folder1, folder2, folder3})
		if isfield(S, 'cachedPairFiles1') && isfield(S, 'cachedPairFiles3') && ...
			 isfield(S, 'cachedPairTimes1') && isfield(S, 'cachedPairTimes3') && ...
			 isfield(S, 'cachedTolerance') && isfield(S, 'cachedPointStride') && isfield(S, 'cachedFolders') && ...
			 isfield(S, 'cachedColumnOnly') && isequal(S.cachedColumnOnly, centralColumnOnly) && ...
			 isequal(S.cachedPairFiles1, pairFiles1) && ...
			 isequal(S.cachedPairFiles3, pairFiles3) && ...
			 isequal(S.cachedPairTimes1, pairTimes1) && ...
			 isequal(S.cachedPairTimes3, pairTimes3) && ...
			 isequal(S.cachedTolerance, timeTolerance) && ...
			 isequal(S.cachedPointStride, pointStride) && ...
			 isequal(S.cachedFolders, {folder1, folder3})
			frames1 = S.frames1;
			% frames2 = S.frames2;
			frames3 = S.frames3;
			frameTimes1 = S.frameTimes1;
			% frameTimes2 = S.frameTimes2;
			frameTimes3 = S.frameTimes3;
			cacheLoaded = true;
			fprintf('Loaded %d frames from MAT cache.\n', numel(frames1));
		end
	end

	if ~cacheLoaded
		frames1 = cell(nFrames, 1);
		% frames2 = cell(nFrames, 1);
		frames3 = cell(nFrames, 1);
		fprintf('Preloading %d frames from CSV...\n', nFrames);

		for k = 1:nFrames
			file1 = pairFiles1{k};
			% file2 = pairFiles2{k};
			file3 = pairFiles3{k};

			% if ~isfile(file1) || ~isfile(file2) || ~isfile(file3)
			if ~isfile(file1) || ~isfile(file3)
				frames1{k} = [];
				% frames2{k} = [];
				frames3{k} = [];
				continue;
			end

			[frames1{k}, frameTimes1(k)] = readSnapshotXYZH(file1, opts1, pointStride, keepLabels1);
			% [frames2{k}, frameTimes2(k)] = readSnapshotXYZH(file2, opts2, pointStride, keepLabels2);
			[frames3{k}, frameTimes3(k)] = readSnapshotXYZH(file3, opts3, pointStride, keepLabels3);
		end

		if useMatCache
			cachedPairFiles1 = pairFiles1;
			% cachedPairFiles2 = pairFiles2;
			cachedPairFiles3 = pairFiles3;
			cachedPairTimes1 = pairTimes1;
			% cachedPairTimes2 = pairTimes2;
			cachedPairTimes3 = pairTimes3;
			cachedTolerance = timeTolerance;
			cachedPointStride = pointStride;
			% cachedFolders = {folder1, folder2, folder3};
			cachedFolders = {folder1, folder3};
			cachedColumnOnly = centralColumnOnly;
			% save(cacheFile, 'frames1', 'frames2', 'frames3', 'frameTimes1', 'frameTimes2', 'frameTimes3', 'cachedPairFiles1', 'cachedPairFiles2', 'cachedPairFiles3', 'cachedPairTimes1', 'cachedPairTimes2', 'cachedPairTimes3', 'cachedTolerance', 'cachedPointStride', 'cachedFolders', '-v7.3');
			save(cacheFile, 'frames1', 'frames3', 'frameTimes1', 'frameTimes3', 'cachedPairFiles1', 'cachedPairFiles3', 'cachedPairTimes1', 'cachedPairTimes3', 'cachedTolerance', 'cachedPointStride', 'cachedFolders', 'cachedColumnOnly', '-v7.3');
			fprintf('Saved MAT cache to %s\n', cacheFile);
		end
	end
end

% Initialize figure and plot handles (updated in-place every frame)
fig = figure('Color', 'w', 'Position', [50 50 videoSize]);
ax = axes(fig);
hold(ax, 'on');
grid(ax, 'on');

h1 = scatter3(ax, nan, nan, nan, 18, 'filled', 'MarkerFaceColor', [0.00 0.30 0.90]);
% h2 = scatter3(ax, nan, nan, nan, 18, 'filled', 'MarkerFaceColor', [0.95 0.85 0.10]);
h3 = scatter3(ax, nan, nan, nan, 18, 'filled', 'MarkerFaceColor', [0.90 0.25 0.20]);

% Analytical solution: x and y are fixed, only z (water height) changes in time
xRitter = linspace(0, L, nRitter);
hRitter = plot3(ax, xRitter, ritterY*ones(size(xRitter)), nan(size(xRitter)), 'k-','LineWidth', 2);

xlabel(ax, 'xp');
ylabel(ax, 'yp');
zlabel(ax, 'hp');
% Side view: look along y so x is horizontal and z is vertical (still 3D data).
view(ax, 0, 0);
% legend(ax, [h1 h2 h3 hRitter], {'Cubic Bsplines','Quadratic Bsplines','linear','Analytical (Ritter)'}, 'Location', 'southwest');
legend(ax, [h1 h3 hRitter], {'Projected height','original','Analytical (Ritter)'}, 'Location', 'southwest');

% Optional video writer
if saveVideo
	vw = VideoWriter(videoName, 'MPEG-4');
	vw.FrameRate = videoFPS;
	open(vw);
end

% Main animation loop
for k = 1:nFrames
	time1 = pairTimes1(k);
	% time2 = pairTimes2(k);
	time3 = pairTimes3(k);

	if preloadAllFrames
		A = frames1{k};
		% B = frames2{k};
		C = frames3{k};
		time1 = frameTimes1(k);
		% time2 = frameTimes2(k);
		time3 = frameTimes3(k);
		% if isempty(A) || isempty(B) || isempty(C)
		if isempty(A) || isempty(C)
			fprintf('Skipping missing preloaded pair at time %.6f s\n', pairTimes1(k));
			continue;
		end
	else
		file1 = pairFiles1{k};
		% file2 = pairFiles2{k};
		file3 = pairFiles3{k};

		% if ~isfile(file1) || ~isfile(file2) || ~isfile(file3)
		if ~isfile(file1) || ~isfile(file3)
			fprintf('Skipping missing pair at time %.6f s\n', pairTimes1(k));
			continue;
		end

		[A, time1] = readSnapshotXYZH(file1, opts1, pointStride, keepLabels1);
		% [B, time2] = readSnapshotXYZH(file2, opts2, pointStride, keepLabels2);
		[C, time3] = readSnapshotXYZH(file3, opts3, pointStride, keepLabels3);
	end

	h1.XData = A(:,1);
	h1.YData = A(:,2);
	h1.ZData = A(:,3);

	% h2.XData = B(:,1);
	% h2.YData = B(:,2);
	% h2.ZData = B(:,3);

	h3.XData = C(:,1);
	h3.YData = C(:,2);
	h3.ZData = C(:,3);

	hRitter.ZData = ritterDepth(xRitter, time1, hl, x0, g);

	title(ax, sprintf('Dam-break profile:  T = %.2f s, cubic BF, ppcx=10, hx=1', time1));
	xlim(ax, [0 100]);
	ylim(ax, [0 30]);
	zlim(ax, [0 6]);
	drawnow limitrate;

	if saveVideo
		writeVideo(vw, getframe(fig));
	end

	if pauseSeconds > 0
		pause(pauseSeconds);
	end
end

if saveVideo
	close(vw);
end


% ------------------------------- helpers ----------------------------------
function h = ritterDepth(x, t, hl, x0, g)
	% Ritter solution of the dam break on a dry bed: water height h(x,t).
	c0 = sqrt(g*hl);
	if t <= 0
		% The formula divides by t: at t = 0 use the initial step.
		h = hl * (x <= x0);
		return;
	end
	h = zeros(size(x));
	h(x < x0 - t*c0) = hl;                       % undisturbed water
	wave = (x >= x0 - t*c0) & (x <= x0 + 2*t*c0);  % rarefaction wave up to the front
	h(wave) = 4/(9*g) * (c0 - (x(wave) - x0)/(2*t)).^2;
end

function [times, filesOut] = listSnapshotsByTime(folderPath, pattern)
	files = dir(fullfile(folderPath, pattern));
	times = [];
	filesOut = {};
	for i = 1:numel(files)
		time_s = parseSnapshotTime(files(i).name);
		if ~isnan(time_s)
			times(end+1) = time_s; %#ok<AGROW>
			filesOut{end+1} = fullfile(folderPath, files(i).name); %#ok<AGROW>
		end
	end
	[times, idx] = sort(times);
	filesOut = filesOut(idx);
end

function [pTimes1, pFiles1, pTimes2, pFiles2] = pairByTimeTolerance(times1, files1, times2, files2, tol)
	pTimes1 = [];
	pFiles1 = {};
	pTimes2 = [];
	pFiles2 = {};

	i = 1;
	j = 1;
	while i <= numel(times1) && j <= numel(times2)
		dt = times1(i) - times2(j);
		if abs(dt) <= tol
			pTimes1(end+1) = times1(i); %#ok<AGROW>
			pFiles1{end+1} = files1{i}; %#ok<AGROW>
			pTimes2(end+1) = times2(j); %#ok<AGROW>
			pFiles2{end+1} = files2{j}; %#ok<AGROW>
			i = i + 1;
			j = j + 1;
		elseif dt < 0
			i = i + 1;
		else
			j = j + 1;
		end
	end
end

function [pTimes1, pFiles1, pTimes2, pFiles2, pTimes3, pFiles3] = pairThreeByTimeTolerance(times1, files1, times2, files2, times3, files3, tol)
	pTimes1 = [];
	pFiles1 = {};
	pTimes2 = [];
	pFiles2 = {};
	pTimes3 = [];
	pFiles3 = {};

	i = 1;
	j = 1;
	k = 1;
	while i <= numel(times1) && j <= numel(times2) && k <= numel(times3)
		tvals = [times1(i), times2(j), times3(k)];
		if max(tvals) - min(tvals) <= tol
			pTimes1(end+1) = times1(i); %#ok<AGROW>
			pFiles1{end+1} = files1{i}; %#ok<AGROW>
			pTimes2(end+1) = times2(j); %#ok<AGROW>
			pFiles2{end+1} = files2{j}; %#ok<AGROW>
			pTimes3(end+1) = times3(k); %#ok<AGROW>
			pFiles3{end+1} = files3{k}; %#ok<AGROW>
			i = i + 1;
			j = j + 1;
			k = k + 1;
		elseif times1(i) == min(tvals)
			i = i + 1;
		elseif times2(j) == min(tvals)
			j = j + 1;
		else
			k = k + 1;
		end
	end
end

function [xyzh, time_s] = readSnapshotXYZH(filePath, opts, pointStride, keepLabels)
	% keepLabels empty: return all particles. Otherwise opts must also select
	% the 'label' column (4th): keep only those labels and drop the column.
	[~, fileName, ext] = fileparts(filePath);
	time_s = parseSnapshotTime([fileName ext]);
	T = readtable(filePath, opts);
	xyzh = T{:, :};
	if ~isempty(keepLabels)
		xyzh = xyzh(ismember(xyzh(:,4), keepLabels), 1:3);
	end
	if pointStride > 1
		xyzh = xyzh(1:pointStride:end, :);
	end
end

function opts = addLabelColumn(opts)
	% Append the 'label' column (particle id) to the selected variables.
	% contains(): tolerant to quotes/spaces the header may leave in the name.
	idx = find(contains(opts.VariableNames, 'label'), 1);
	if isempty(idx)
		error('Column ''label'' not found: needed for centralColumnOnly.');
	end
	opts.SelectedVariableNames = [opts.SelectedVariableNames, opts.VariableNames(idx)];
end

function labels = centralColumnLabels(filePath, time_s, opts)
	% Labels of the particles in the central column: those whose y equals the
	% largest y strictly below the middle of the particle y-extent.
	% Read from the given (earliest) snapshot, ideally the initial one.
	if time_s > 0
		warning('Central column picked at t = %.3f s, not at t = 0: %s', time_s, filePath);
	end
	T = readtable(filePath, opts);
	D = T{:, :};
	y = D(:,2);
	lab = D(:,4);
	tol = 1e-9 * max(1, max(y) - min(y));
	yMid = (min(y) + max(y)) / 2;
	below = y(y < yMid - tol);
	if isempty(below)
		error('No particle column below mid-domain in %s', filePath);
	end
	yCol = max(below);
	labels = lab(abs(y - yCol) <= tol);
	fprintf('Central column: y = %g (%d particles) in %s\n', yCol, numel(labels), filePath);
end

function time_s = parseSnapshotTime(fileName)
	% The file name stores the time in milliseconds: convert it to seconds.
	time_s = NaN;
	tok = regexp(fileName, '^nc_particles_([0-9]+)ms\.csv$', 'tokens', 'once');
	if ~isempty(tok)
		time_s = str2double(tok{1}) / 1000;
	end
end




