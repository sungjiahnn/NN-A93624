function whiskerMotion(videoFile)
% whiskerMotion  Whisker movement from video: frame-to-frame motion inside a box (no angle).
%
%   whiskerMotion
%   whiskerMotion(videoFile)
%
% For every frame the box is filtered to keep thin bright structures (whiskers), and the mean
% absolute change from the previous frame is taken. Noise handling:
%   - repeated frames (screen recording) carry no motion -> removed and interpolated
%   - single-frame spikes -> median filter (spikeWin)
%   - remaining frame noise -> moving mean (smoothWin)
%   - scaled so that 1 = rest level (median of the quietest half of frames)
% No threshold is applied here; whisking periods are set later together with body motion.
% Needs the Image Processing Toolbox and the Signal Processing Toolbox (medfilt1).

%% Settings
polarity    = 'bright';       % 'bright' = whiskers brighter than background, 'dark'
lineSigma   = 1;              % px, smoothing (pixel noise)
bgSigma     = 6;              % px, blur subtracted as background (keeps thin structures)
spikeWin    = 0.05;           % s, median filter for single-frame spikes
smoothWin   = 0.25;           % s, moving mean after the median filter
puffOn      = [20 40 80 100 140 160 200 220 260 280];   % s, puff onsets (plot only; [] = none)
puffDur     = 5;              % s
useSavedROI = 'ask';          % saved box exists: 'ask' (dialog), 'yes' (reuse), 'no' (redraw)
nPreview    = 40;             % frames read to make the box-drawing images

% Video
if nargin < 1 || isempty(videoFile)
    [f, pth] = uigetfile({'*.mp4;*.avi;*.mov', 'Video files'}, 'Select the whisker video');
    if isequal(f, 0), return; end
    videoFile = fullfile(pth, f);
end
[pth, nm] = fileparts(videoFile);
v = VideoReader(videoFile);
fps = v.FrameRate;
nF  = floor(v.Duration * fps);
fprintf('%s: %.1f fps, ~%d frames\n', nm, fps, nF);

% Box (same file as whiskerAngleRadon.m, so a box drawn there can be reused)
roiFile = fullfile(pth, [nm '_whiskerROI.mat']);
reuse = false;
if isfile(roiFile)
    switch lower(useSavedROI)
        case 'yes', reuse = true;
        case 'ask'
            reuse = strcmp(questdlg(sprintf('A saved box exists for %s. Use it?', nm), ...
                'Whisker box', 'Use saved box', 'Draw new box', 'Use saved box'), 'Use saved box');
    end
end
if reuse
    L = load(roiFile, 'rect'); rect = L.rect;
else
    rect = drawBox(v, fps, nF, puffOn, puffDur, nPreview);
    refPhi = NaN; save(roiFile, 'rect', 'refPhi');
end
r1 = max(1, round(rect(2))); r2 = min(v.Height, round(rect(2) + rect(4)));
c1 = max(1, round(rect(1))); c2 = min(v.Width,  round(rect(1) + rect(3)));
sgn = 1; if strcmpi(polarity, 'dark'), sgn = -1; end
W = single(hann(r2 - r1 + 1) * hann(c2 - c1 + 1)');      % down-weights the box edges

% Frame-to-frame motion (one sequential pass through the video)
raw = nan(nF + 10, 1); rep = false(nF + 10, 1);
v.CurrentTime = 0; k = 0; prevI = []; prevF = [];
tic
while hasFrame(v)
    k = k + 1;
    I = readFrame(v);
    if size(I, 3) == 3, I = I(r1:r2, c1:c2, 2); else, I = I(r1:r2, c1:c2); end  % green channel = gray for IR video
    if ~isempty(prevI), rep(k) = isequal(I, prevI); end
    prevI = I;
    F = imgaussfilt(single(I), lineSigma);
    F = sgn * (F - imgaussfilt(F, bgSigma)); F(F < 0) = 0;
    F = F .* W;
    if ~isempty(prevF), raw(k) = mean(abs(F - prevF), 'all'); end
    prevF = F;
    if mod(k, 6000) == 0, fprintf('  %d frames (%.0f s)\n', k, toc); end
end
nF = k; raw = raw(1:nF); rep = rep(1:nF);
fprintf('Done: %d frames in %.0f s\n', nF, toc);
if mean(rep) > 0.05
    fprintf('Note: %.0f%% of frames repeat the previous frame (screen recording); interpolated.\n', ...
        100 * mean(rep));
end

% Noise filtering and scaling
raw(rep) = NaN;
raw = fillmissing(raw, 'linear', 'EndValues', 'nearest');
m = medfilt1(raw, max(3, 2 * floor(spikeWin * fps / 2) + 1), 'truncate');
m = movmean(m, max(1, round(smoothWin * fps)));
restLevel = median(m(m <= median(m)));                       % quietest half of frames

% Save
whiskerMotion    = (m / restLevel)';
whiskerMotionRaw = (raw / restLevel)';
time_s           = (0:nF-1) / fps;
samplingRate     = fps;
repeatedFrame    = rep';
roiPos           = round(rect);
settings = struct('polarity', polarity, 'lineSigma', lineSigma, 'bgSigma', bgSigma, ...
    'spikeWin', spikeWin, 'smoothWin', smoothWin, 'restLevel', restLevel);
save(fullfile(pth, [nm '_whiskerMotion.mat']), 'whiskerMotion', 'whiskerMotionRaw', 'time_s', ...
    'samplingRate', 'repeatedFrame', 'puffOn', 'puffDur', 'roiPos', 'settings', 'videoFile');
fprintf('Saved %s_whiskerMotion.mat\n', nm);

% Plot: filtered trace with puff windows
fig = figure('Color', 'w', 'Position', [50 300 1300 300]);
ax = axes(fig); hold(ax, 'on');
plot(ax, time_s, whiskerMotion, 'k');
shadePuffs(ax, puffOn, puffDur);
xlabel(ax, 'Time (s)'); ylabel(ax, 'Whisker motion (x rest)');
title(ax, sprintf('%s  (orange = puff)', nm), 'Interpreter', 'none');
exportgraphics(fig, fullfile(pth, [nm '_whiskerMotion.png']), 'Resolution', 150);
end

%% ---------------------------------------------------------------------
function rect = drawBox(v, fps, nF, puffOn, puffDur, nPreview)
% Builds the preview images frame by frame (no frame stacks kept in memory):
%   left  = SD over frames spread through the video (moving whiskers are bright)
%   right = max over frames inside puff windows (where whiskers go during puffs)
idx = unique(round(linspace(1, max(nF - 1, 1), nPreview)));
s1 = zeros(v.Height, v.Width); s2 = s1;
for k = idx
    I = gray(read(v, k)); s1 = s1 + I; s2 = s2 + I.^2;
end
n = numel(idx);
sdImg = sqrt(max(s2 / n - (s1 / n).^2, 0));
mx = [];
if ~isempty(puffOn)
    pf = round((puffOn(:) + [0.25 0.5 0.75] * puffDur) * fps)';
    pf = pf(:)';                                   % row vector, so the for loop runs per frame
    pf = pf(pf >= 1 & pf <= nF - 1);
    pf = pf(round(linspace(1, numel(pf), min(numel(pf), nPreview))));
    mx = zeros(v.Height, v.Width);
    for k = pf, mx = max(mx, gray(read(v, k))); end
end
fig = figure('Color', 'w', 'Name', 'Whisker box', 'Position', [50 100 1300 500]);
if ~isempty(mx)
    subplot(1, 2, 2); imshow(mx, []); title('Max over frames during puffs');
    subplot(1, 2, 1);
end
imshow(sdImg, []);
title({'SD over frames', 'Draw a box over the whiskers (rest and puff positions), double-click'});
h = drawrectangle('Color', 'c'); wait(h); rect = h.Position;
close(fig);
end

function G = gray(I)
if size(I, 3) == 3, I = I(:, :, 2); end
G = double(I);
end

function shadePuffs(ax, puffOn, puffDur)
yl = ylim(ax);
for p = puffOn(:)'
    h = patch(ax, [p p+puffDur p+puffDur p], yl([1 1 2 2]), [1 0.85 0.5], ...
        'EdgeColor', 'none', 'FaceAlpha', 0.5);
    uistack(h, 'bottom');
end
ylim(ax, yl);
end
