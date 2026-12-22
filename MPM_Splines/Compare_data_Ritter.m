clear;
close all;

% -------------------------------------------------------------------------
% Animated plot of the cubic B-spline dam-break run from CSV snapshots,
% together with the analytical (Ritter) solution evaluated at each plotted time.
% Snapshot files are expected as: nc_particles_<time>ms.csv
% (the old nc_particles_<time>s.csv names are still accepted)
% -------------------------------------------------------------------------

folder1 = '/home/leonsalvu/Tesi/quadgrid/MPM_Splines/';

pattern = 'nc_particles_*ms.csv';

% Frame controls
frameStride = 1;      % 1 = use all available snapshots, 2 = every second snapshot
pointStride = 1;      % 1 = plot all particles, >1 = decimate points for speed
pauseSeconds = 0.5;  % small pause for smoother visual evolution

% Optional video recording
saveVideo = false;
videoName = 'dambreak_gr2_altezza_proiettata_alpha0.98.mp4';
videoFPS  = 0.9;
videoSize = [1920 1080];  % [width height] in pixels for recorded frames

% Performance options
preloadAllFrames = true;   % true = smoother playback (reads all frames once)
useMatCache      = false;   % true = reuse parsed frames on next runs
cacheFile        = 'dambreak_ritter_cache.mat';

% Analytical (Ritter) dam-break solution, evaluated at the time of the run
hl = 5;                    % [m] initial water height upstream of the dam
x0 = 50;                   % [m] dam position
L  = 100;                  % [m] domain length (the curve is drawn on [0, L])
g  = 9.81;                 % [m/s^2] gravity
nRitter = 250;             % number of points of the analytical curve
ritterY = 0;               % y-plane where the curve is drawn (inside ylim, in front of the particles for view(0,0))





% Discover snapshots by embedded time.
[pairTimes1, pairFiles1] = listSnapshotsByTime(folder1, pattern);

if isempty(pairFiles1)
	error('No snapshots found. Check folder1 and the file names (nc_particles_<time>ms.csv).');
end

pairSel = 1:frameStride:numel(pairFiles1);
pairTimes1 = pairTimes1(pairSel);
pairFiles1 = pairFiles1(pairSel);

% Build import options once and read only needed columns [1,2,23]
sampleFile1 = pairFiles1{1};

opts1 = detectImportOptions(sampleFile1);
opts1.SelectedVariableNames = opts1.VariableNames([1 2 23]);

nFrames = numel(pairFiles1);
frames1 = {};
frameTimes1 = nan(nFrames, 1);

if preloadAllFrames
	cacheLoaded = false;

	if useMatCache && isfile(cacheFile)
		S = load(cacheFile, 'frames1', 'cachedPairFiles1', 'cachedPairTimes1', 'cachedPointStride', 'cachedFolders', 'frameTimes1');
		if isfield(S, 'cachedPairFiles1') && isfield(S, 'cachedPairTimes1') && ...
			 isfield(S, 'cachedPointStride') && isfield(S, 'cachedFolders') && ...
			 isequal(S.cachedPairFiles1, pairFiles1) && ...
			 isequal(S.cachedPairTimes1, pairTimes1) && ...
			 isequal(S.cachedPointStride, pointStride) && ...
			 isequal(S.cachedFolders, {folder1})
			frames1 = S.frames1;
			frameTimes1 = S.frameTimes1;
			cacheLoaded = true;
			fprintf('Loaded %d frames from MAT cache.\n', numel(frames1));
		end
	end

	if ~cacheLoaded
		frames1 = cell(nFrames, 1);
		fprintf('Preloading %d frames from CSV...\n', nFrames);

		for k = 1:nFrames
			file1 = pairFiles1{k};

			if ~isfile(file1)
				frames1{k} = [];
				continue;
			end

			[frames1{k}, frameTimes1(k)] = readSnapshotXYZH(file1, opts1, pointStride);
		end

		if useMatCache
			cachedPairFiles1 = pairFiles1;
			cachedPairTimes1 = pairTimes1;
			cachedPointStride = pointStride;
			cachedFolders = {folder1};
			save(cacheFile, 'frames1', 'frameTimes1', 'cachedPairFiles1', 'cachedPairTimes1', 'cachedPointStride', 'cachedFolders', '-v7.3');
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

% Analytical solution: x and y are fixed, only z (water height) changes in time
xRitter = linspace(0, L, nRitter);
hRitter = plot3(ax, xRitter, ritterY*ones(size(xRitter)), nan(size(xRitter)), 'k-', 'LineWidth', 2);

xlabel(ax, 'xp');
ylabel(ax, 'yp');
zlabel(ax, 'hp');
% Side view: look along y so x is horizontal and z is vertical (still 3D data).
view(ax, 0, 0);
legend(ax, [h1 hRitter], {'Quadratic Bsplines','Analytical (Ritter)'}, 'Location', 'southwest');

% Optional video writer
if saveVideo
	vw = VideoWriter(videoName, 'MPEG-4');
	vw.FrameRate = videoFPS;
	open(vw);
end

% Main animation loop
for k = 1:nFrames
	time1 = pairTimes1(k);

	if preloadAllFrames
		A = frames1{k};
		time1 = frameTimes1(k);
		if isempty(A)
			fprintf('Skipping missing preloaded snapshot at time %.6f s\n', pairTimes1(k));
			continue;
		end
	else
		file1 = pairFiles1{k};

		if ~isfile(file1)
			fprintf('Skipping missing snapshot at time %.6f s\n', pairTimes1(k));
			continue;
		end

		[A, time1] = readSnapshotXYZH(file1, opts1, pointStride);
	end

	h1.XData = A(:,1);
	h1.YData = A(:,2);
	h1.ZData = A(:,3);

	hRitter.ZData = ritterDepth(xRitter, time1, hl, x0, g);

	title(ax, sprintf('Dam-break profile:  t = %.6f s', time1));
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

function [xyzh, time_s] = readSnapshotXYZH(filePath, opts, pointStride)
	[~, fileName, ext] = fileparts(filePath);
	time_s = parseSnapshotTime([fileName ext]);
	T = readtable(filePath, opts);
	xyzh = T{:, :};
	if pointStride > 1
		xyzh = xyzh(1:pointStride:end, :);
	end
end

function time_s = parseSnapshotTime(fileName)
	% Time in seconds from the file name: <time>ms.csv (new) or <time>s.csv (old).
	time_s = NaN;
	tok = regexp(fileName, '^nc_particles_([0-9]*\.?[0-9]+)(ms|s)\.csv$', 'tokens', 'once');
	if ~isempty(tok)
		time_s = str2double(tok{1});
		if strcmp(tok{2}, 'ms')
			time_s = time_s / 1000;
		end
	end
end
