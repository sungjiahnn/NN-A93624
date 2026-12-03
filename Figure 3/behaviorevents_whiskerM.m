%% behaviorevents.m
% Categorize each frame of a session into rest / motion / whisking / puff states,
% from whisker motion (whiskerMotion.m) and body motion (*_Mresults.mat).
%
% Run inside a session folder. Inputs:
%   *_whiskerMotion.mat : whiskerMotion, time_s, samplingRate   (from whiskerMotion.m)
%   *_Mresults.mat      : displacement (and/or displacementAcceleration)
%
% Both traces are baseline-corrected (slow drift removed, puff windows excluded) and
% expressed in robust SD units above rest, so one threshold works across sessions.
% Thresholds are set interactively.
%
% Output (session folder):
%   behaviorcategory.mat : category (0-5, one value per frame) and everything used to make it
%   behaviorcategory.fig / .png
%
% category codes:
%   0 = resting, 1 = motion, 2 = motion + whisking, 3 = voluntary whisking,
%   4 = puff whisking, 5 = puff + motion

clearvars; close all

%% Settings
puffOn      = [20 40 80 100 140 160 200 220 260 280];   % s, puff onsets
puffDur     = 5;        % s, puff window
baseWin     = 8;        % s, running median
baseIter    = 4;        % how often the baseline is re-estimated with active periods removed
baseGrow    = 0.5;      % s, active periods are padded by this much before being removed
baseActiveK = 2.5;      % a sample above baseline + this many SD is 'active' and is left out
baseMaxBout = 20;       % s. An 'active' stretch longer than this is treated as a baseline
bodyMode    = 'absdiff';% 'absdiff' = smoothed |frame-to-frame change| of the displacement
                        % 'raw' = the saved trace as it is
smoothWin   = 0.25;     % s, moving mean applied to body motion 
whiskK      = 3;        % whisking threshold, robust SD above baseline 
motionK     = 3;        % body-motion threshold, robust SD above baseline 
minDur      = 0.2;      % s, shortest event kept
mergeGap    = 0.2;      % s, events closer than this are merged

%% Load whisker motion
wf = dir('*_whiskerMotion.mat');
wf = wf(~startsWith({wf.name}, '._'));            % skip macOS resource files
if isempty(wf), error('No *_whiskerMotion.mat in this folder. Run whiskerMotion.m first.'); end
if numel(wf) > 1
    [s, ok] = listdlg('ListString', {wf.name}, 'SelectionMode', 'single', ...
        'PromptString', 'Which whisker file?', 'ListSize', [420 120]);
    if ~ok, return; end
    wf = wf(s);
end
whiskerFile = wf.name;
W = load(whiskerFile, 'whiskerMotion', 'samplingRate');
whisk = W.whiskerMotion(:);
fps = W.samplingRate;
samplingRate = fps;
fprintf('Whisker: %s (%d frames, %.1f fps)\n', wf.name, numel(whisk), fps);

%% Load body motion
mf = dir('*_Mresults.mat');
mf = mf(~startsWith({mf.name}, '._'));            % skip macOS resource files
if isempty(mf), error('No *_Mresults.mat in this folder.'); end
if numel(mf) > 1
    [s, ok] = listdlg('ListString', {mf.name}, 'SelectionMode', 'single', ...
        'PromptString', 'Which body-motion file?', 'ListSize', [420 120]);
    if ~ok, return; end
    mf = mf(s);
end
motionFile = mf.name;
M = load(motionFile);
fprintf('Body file: %s\n', motionFile);
if isfield(M, 'displacement')
    bodyRaw = M.displacement(:); bodyVar = 'displacement';
elseif isfield(M, 'displacementAcceleration')
    bodyRaw = M.displacementAcceleration(:); bodyVar = 'displacementAcceleration';
else
    error('%s has neither displacement nor displacementAcceleration.', motionFile);
end
switch lower(bodyMode)
    case 'absdiff'
        body = [0; abs(diff(bodyRaw))];           % derivative first, then rectify
    case 'raw'
        body = abs(bodyRaw);
    otherwise
        error('bodyMode must be ''absdiff'' or ''raw''.');
end
body = movmean(body, max(1, round(smoothWin * fps)));
fprintf('Body signal: %s (%s)\n', bodyVar, bodyMode);
fprintf('Body: %d frames\n', numel(body));

%% Match lengths
n = min(numel(whisk), numel(body));
if numel(whisk) ~= numel(body)
    fprintf('Lengths differ by %d frames; both trimmed to %d.\n', abs(numel(whisk) - numel(body)), n);
end
whisk = whisk(1:n); body = body(1:n);
t = (0:n-1)' / fps;
inPuff = false(n, 1);
for p = puffOn(:)', inPuff = inPuff | (t >= p & t < p + puffDur); end

%% Baseline correction -> robust SD units above rest
[whiskZ, whiskBase] = baselineZ(whisk, inPuff, fps, baseWin, baseIter, baseGrow, baseActiveK, baseMaxBout);
[bodyZ,  bodyBase]  = baselineZ(body,  inPuff, fps, baseWin, baseIter, baseGrow, baseActiveK, baseMaxBout);
fprintf(['Baseline removed with a %g s running median (%d passes). Residual drift: ' ...
    'whisker %.1f SD, body %.1f SD (5th-95th percentile of the quiet signal).\n'], ...
    baseWin, baseIter, driftSpan(whiskZ, inPuff), driftSpan(bodyZ, inPuff));

%% Thresholds
while true
    WSevent = cleanEvents(whiskZ > whiskK, round(minDur * fps), round(mergeGap * fps));
    MTevent = cleanEvents(bodyZ  > motionK, round(minDur * fps), round(mergeGap * fps));
    fig = figure(7); clf(fig); set(fig, 'Color', 'w', 'Position', [40 80 1400 800]);
    ax(1) = subplot(4, 1, 1); hold on
    plot(t, whiskZ, 'k'); yline(whiskK, 'r', 'threshold'); yline(0, ':', 'Color', [0.6 0.6 0.6]);
    shadePuffs(ax(1), puffOn, puffDur); ylabel('Whisker (SD above rest)');
    title(sprintf('whiskK = %.1f -> whisking %.1f%% of time | motionK = %.1f -> motion %.1f%%', ...
        whiskK, 100 * mean(WSevent), motionK, 100 * mean(MTevent)));
    ax(2) = subplot(4, 1, 2); hold on
    plot(t, bodyZ, 'k'); yline(motionK, 'r', 'threshold'); yline(0, ':', 'Color', [0.6 0.6 0.6]);
    shadePuffs(ax(2), puffOn, puffDur); ylabel('Body (SD above rest)');
    ax(3) = subplot(4, 1, 3); hold on
    area(t, double(WSevent), 'FaceColor', [0.3 0.5 0.9], 'EdgeColor', 'none');
    area(t, -double(MTevent), 'FaceColor', [0.9 0.5 0.3], 'EdgeColor', 'none');
    shadePuffs(ax(3), puffOn, puffDur); ylim([-1.2 1.2]); yticks([-1 1]);
    yticklabels({'motion', 'whisking'});
    linkaxes(ax(1:3), 'x'); xlim([0 t(end)]);
    drawnow

    answer = inputdlg({'whisker threshold (SD above rest):', 'body motion threshold (SD above rest):', ...
        'accept? (y/n)'}, 'Thresholds', [1 40], ...
        {num2str(whiskK), num2str(motionK), 'y'});
    if isempty(answer), return; end
    whiskK  = str2double(answer{1});
    motionK = str2double(answer{2});
    if strcmpi(strtrim(answer{3}), 'y'), break; end
end

%% Categories
% 0 = rest, 1 = motion, 2 = motion + whisking, 3 = voluntary whisking,
% 4 = puff whisking, 5 = puff + motion
category = zeros(1, n);
category(~inPuff' &  WSevent' & ~MTevent') = 3;
category(~inPuff' & ~WSevent' &  MTevent') = 1;
category(~inPuff' &  WSevent' &  MTevent') = 2;
category( inPuff' & ~MTevent')             = 4;
category( inPuff' &  MTevent')             = 5;
allwhisker = double(category > 1);

fprintf('\nFraction of time per category:\n');
names = {'0 rest', '1 motion', '2 motion+whisk', '3 whisking', '4 puff whisk', '5 puff+motion'};
for c = 0:5, fprintf('  %-16s %5.1f%%\n', names{c+1}, 100 * mean(category == c)); end
fprintf('Whisking during puff windows: %.1f%% of puff time (vs %.1f%% outside)\n', ...
    100 * mean(WSevent(inPuff)), 100 * mean(WSevent(~inPuff)));

%% Category plot
figure(8); clf; set(gcf, 'Color', 'w', 'Position', [40 80 1400 300]);
imagesc(t, 1, category); colormap(jet(6)); caxis([-0.5 5.5]);
cb = colorbar('Ticks', 0:5, 'TickLabels', names); cb.TickLabelInterpreter = 'none';
yticks([]); xlabel('Time (s)'); title('Behavior category');

%% Save
settings = struct('whiskK', whiskK, 'motionK', motionK, 'baseWin', baseWin, 'baseIter', baseIter, ...
    'baseGrow', baseGrow, 'baseActiveK', baseActiveK, 'baseMaxBout', baseMaxBout, ...
    'bodyMode', bodyMode, 'bodyVar', bodyVar, ...
    'smoothWin', smoothWin, 'minDur', minDur, 'mergeGap', mergeGap);
save('behaviorcategory.mat', 'category', 'allwhisker', 'WSevent', 'MTevent', 'inPuff', ...
    'whiskZ', 'bodyZ', 'whiskBase', 'bodyBase', 'whisk', 'body', 't', 'samplingRate', ...
    'puffOn', 'puffDur', 'settings', 'whiskerFile', 'motionFile');
savefig(figure(7), 'behaviorcategory.fig');
exportgraphics(figure(8), 'behaviorcategory.png', 'Resolution', 150);
fprintf('Saved behaviorcategory.mat / .fig / .png\n');

%% ---------------------------------------------------------------------
function [z, base, s] = baselineZ(x, excl, fps, baseWin, nIter, growSec, activeK, maxBoutSec)
% Puff windows are excluded. Result is in robust SD units: z = (x - baseline) / SD.
    x = x(:); n = numel(x);
    excl = logical(excl(:));
    w    = max(3, 2 * floor(baseWin * fps / 2) + 1);          % odd window
    grow = max(1, round(growSec * fps));
    maxB = max(1, round(maxBoutSec * fps));

    drop = excl;                                              % samples kept out of the baseline
    base = runMedian(x, drop, w);
    s = NaN;
    for k = 1:nIter
        r  = x - base;
        s  = robustSD(r(~drop));
        if ~(s > 0), break; end
        act = movmax(double(r > activeK * s), grow) > 0;      % active periods, slightly padded
        act = dropLong(act, maxB);                            % a very long one is a level shift
        newDrop = excl | act;
        if all(newDrop) || isequal(newDrop, drop), break; end
        drop = newDrop;
        base = runMedian(x, drop, w);
    end

    r = x - base;
    s = robustSD(r(~drop));
    if ~(s > 0), s = robustSD(r(~excl)); end
    if ~(s > 0), s = std(r); end
    z = r / max(s, eps);
end

function b = runMedian(x, drop, w)
% running median that ignores the dropped samples; gaps are filled by interpolation
    xq = x; xq(drop) = NaN;
    b = movmedian(xq, w, 'omitnan', 'Endpoints', 'shrink');
    if all(isnan(b)), b = repmat(median(x), size(x)); return; end
    b = fillmissing(b, 'linear', 'EndValues', 'nearest');
end

function x = dropLong(x, maxLen)
% runs of true longer than maxLen are set to false 
    x = logical(x(:));
    d = diff([false; x; false]);
    st = find(d == 1); en = find(d == -1) - 1;
    for i = find((en - st + 1) > maxLen)'
        x(st(i):en(i)) = false;
    end
end

function s = robustSD(v)
    v = v(isfinite(v));
    if numel(v) < 10, s = NaN; return; end
    s = 1.4826 * mad(v, 1);
end

function x = cleanEvents(x, minLen, gapLen)
% merge events separated by less than gapLen, then drop events shorter than minLen
    x = logical(x(:));
    x = ~dropShort(~x, gapLen);
    x = dropShort(x, minLen);
end

function x = dropShort(x, minLen)
    x = logical(x(:));
    d = diff([false; x; false]);
    s = find(d == 1); e = find(d == -1) - 1;
    for i = find((e - s + 1) < minLen)'
        x(s(i):e(i)) = false;
    end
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

function d = driftSpan(z, excl)
    v = z(~excl & z < 3);
    if numel(v) < 10, d = NaN; return; end
    sm = movmedian(v, max(3, round(numel(v) / 100)));
    d = prctile(sm, 95) - prctile(sm, 5);
end
