%% ensembleByBehavior.m
% Significant ensembles sorted by behavior.
%
% For each session folder:
%   1) binary activity (cells x imaging frames)
%        source = 'calciumdx'     : onsets/offsets in matlab.mat (region)
%        source = 'runningwindow' : 'activity' saved in ensemblere.mat (runningwindow_Aug31.m)
%   2) % of cells active per frame (silent cells excluded)
%   3) significance threshold (Moda-Sava et al. 2019)
%   4) behavior of each imaging frame from behaviorcategory.mat ('category'):
%        0 rest, 1 motion, 2 motion + whisking, 3 voluntary whisking,
%        4 air-puff whisking, 5 air-puff whisking + motion
%      True rest = rest that has lasted > 3 s (the first 3 s of each rest bout = transient).
%      Each imaging frame gets the behavior that covers most of its time (>= minFrac).
%   5) for every significant frame, its ensemble value (% of cells active) is exported
%      by category:
%        trueRest            : category 0, rest bout > 3 s
%        spontaneousWhisking : category 3
%        motionNoPuff        : category 1 or 2
%        airpuff             : category 4
%        airpuffMotion       : category 5
%        transientRest       : category 0, first 3 s of a rest bout
%      (frames without a clear behavior are not exported)
%
% Output (in each session folder):
%   ensembleByBehavior_frames.csv   one row per significant frame
%   ensembleByBehavior_summary.csv  one row per category
%   ensembleByBehavior.mat
%   ensembleByBehavior_QC.fig      ensemble trace + threshold, frame labels, raw behavior
% With runAll = true, also in the parent folder:
%   ensembleByBehavior_allFrames.csv, ensembleByBehavior_allSummary.csv

clearvars

%% Settings
runAll       = true;          % false = current folder only; true = every subfolder of a chosen folder
source       = 'calciumdx';    % 'calciumdx' (matlab.mat) or 'runningwindow' (ensemblere.mat)
behaviorSec  = 300;            % only used if samplingRate is not saved in behaviorcategory.mat
puffOn       = [20 40 80 100 140 160 200 220 260 280];   % expected puff onsets (s), for the QC figure
puffDur      = 5;
trueRestSec  = 3;              % rest longer than this = true rest
minFrac      = 0.5;            % a frame needs >= this fraction of one behavior to be labeled
nShuffle     = 1000;
pctl         = 99.9;
rngSeed      = 1;

catNames = ["trueRest","spontaneousWhisking","motionNoPuff","airpuff","airpuffMotion","transientRest"];

%% Folders to run
if runAll
    root = uigetdir(pwd, 'Select the parent folder (one subfolder per session)');
    if isequal(root, 0), return; end
    d = dir(root);
    d = d([d.isdir] & ~startsWith({d.name}, '.'));
    folders = string(fullfile(root, {d.name}));
    folders = folders(arrayfun(@(f) isfile(fullfile(f, 'behaviorcategory.mat')), folders));
else
    folders = string(pwd);
end

allFrames = table(); allSummary = table();
for k = 1:numel(folders)
    fprintf('\n=== %s ===\n', folders(k));
    try
        [F, S] = runSession(folders(k), source, behaviorSec, puffOn, puffDur, trueRestSec, minFrac, ...
                            nShuffle, pctl, rngSeed, catNames);
        allFrames  = [allFrames; F];  
        allSummary = [allSummary; S]; 
    catch err
        warning('Skipped %s: %s', folders(k), err.message);
    end
end
if runAll && ~isempty(allSummary)
    writetable(allFrames,  fullfile(root, 'ensembleByBehavior_allFrames.csv'));
    writetable(allSummary, fullfile(root, 'ensembleByBehavior_allSummary.csv'));
    fprintf('\nSaved combined CSVs in %s\n', root);
end


function [F, S] = runSession(folder, source, behaviorSec, puffOn, puffDur, trueRestSec, minFrac, ...
                             nShuffle, pctl, rngSeed, catNames)
[~, sessionName] = fileparts(folder);

% 1) binary activity (cells x frames)
switch source
    case 'calciumdx'
        R = load(fullfile(folder, 'matlab.mat'), 'region'); region = R.region;
        nc0 = numel(region.contours); len = size(region.traces, 2); tmpres = region.timeres;
        B = false(nc0, len);
        for c = 1:nc0
            on = region.onsets{c}; off = region.offsets{c};
            for e = 1:numel(on), B(c, on(e):off(e)) = true; end
        end
    case 'runningwindow'
        R = load(fullfile(folder, 'ensemblere.mat'), 'activity', 'tmpres');
        B = R.activity > 0; tmpres = R.tmpres; len = size(B, 2);
    otherwise
        error('source must be ''calciumdx'' or ''runningwindow''.');
end
B  = B(any(B, 2), :);                       % exclude silent cells
nc = size(B, 1);
pct = mean(B, 1) * 100;                     % ensemble value: % of cells active per frame

% 2) shuffle threshold 
rng(rngSeed);
shufPct = zeros(nShuffle, len);
rows = repmat((1:nc)', 1, len); cols = 0:len-1;
for s = 1:nShuffle
    lag = randi(len, nc, 1) - 1;
    idx = mod(cols - lag, len) + 1;
    shufPct(s, :) = mean(B(rows + (idx - 1) * nc), 1) * 100;
end
thr = prctile(shufPct(:), pctl);
sig = pct > thr;
fprintf('%d cells, %d frames, threshold = %.2f%% of cells, %d significant frames\n', ...
    nc, len, thr, nnz(sig));

% 3) behavior per behavior sample, with true rest
bf = fullfile(folder, 'behaviorcategory.mat');
W  = whos('-file', bf); vars = {W.name};
Cb = load(bf, 'category');
beh = Cb.category(:)';
% Video sampling rate as saved by behaviorevents.m
if ismember('samplingRate', vars)
    Sr = load(bf, 'samplingRate'); Fs = Sr.samplingRate;
else
    Fs = numel(beh) / behaviorSec;
    fprintf('samplingRate not in behaviorcategory.mat; assuming %g s -> %.2f Hz\n', behaviorSec, Fs);
end
fprintf('Behavior: %d samples at %.2f Hz = %.1f s; imaging: %d frames x %.4f s = %.1f s\n', ...
    numel(beh), Fs, numel(beh) / Fs, len, tmpres, len * tmpres);
isRest = beh == 0;
restLen = zeros(size(beh));                 % samples since the start of the current rest bout
for i = 1:numel(beh)
    if isRest(i)
        if i > 1 && isRest(i-1), restLen(i) = restLen(i-1) + 1; else, restLen(i) = 1; end
    end
end
trueRest = isRest & restLen > floor(trueRestSec * Fs);

% behavior code per sample: 1..6 = catNames (6 = transient rest: first 3 s of a rest bout)
code = zeros(size(beh));
code(isRest & ~trueRest)  = 6;
code(trueRest)            = 1;
code(beh == 3)            = 2;
code(beh == 1 | beh == 2) = 3;
code(beh == 4)            = 4;
code(beh == 5)            = 5;

% each air puff as a whole: if there was any motion during the puff (category 5),
% the whole puff window becomes airpuffMotion; otherwise the whole window is airpuff
isPuff = beh == 4 | beh == 5;
pOn  = find(diff([0 isPuff]) == 1);
pOff = find(diff([isPuff 0]) == -1);
puffMoved = false(1, numel(pOn));
for p = 1:numel(pOn)
    w = pOn(p):pOff(p);
    puffMoved(p) = any(beh(w) == 5);
    if puffMoved(p), code(w) = 5; else, code(w) = 4; end
end
fprintf('Air puffs: %d with motion, %d without motion\n', nnz(puffMoved), nnz(~puffMoved));

% 4) behavior label for each imaging frame (majority of its time)
if abs(len * tmpres - numel(beh) / Fs) > 2
    warning('%s: imaging %.1f s vs behavior %.1f s', sessionName, len * tmpres, numel(beh) / Fs);
end
frameCode = zeros(1, len);                  % 0 = no clear label
for f = 1:len
    a = max(1, floor((f - 1) * tmpres * Fs) + 1);
    b = min(numel(beh), floor(f * tmpres * Fs));
    if b < a, continue; end
    seg = code(a:b);
    [m, frq] = mode(seg);
    if m > 0 && frq / numel(seg) >= minFrac, frameCode(f) = m; end
end

% 5) export
frame = find(sig & frameCode > 0)';
F = table(repmat(string(sessionName), numel(frame), 1), frame, (frame - 0.5) * tmpres, ...
    catNames(frameCode(frame))', pct(frame)', ...
    'VariableNames', {'session','frame','time_s','category','ensemblePctCells'});

nCat = numel(catNames);
nFr = zeros(nCat,1); nSig = zeros(nCat,1); meanEns = nan(nCat,1); medEns = nan(nCat,1);
for c = 1:nCat
    inC = frameCode == c;
    nFr(c)  = nnz(inC);
    nSig(c) = nnz(inC & sig);
    if nSig(c) > 0
        meanEns(c) = mean(pct(inC & sig));
        medEns(c)  = median(pct(inC & sig));
    end
end
S = table(repmat(string(sessionName), nCat, 1), catNames', nFr, nFr * tmpres, nSig, ...
    100 * nSig ./ max(nFr, 1), meanEns, medEns, repmat(thr, nCat, 1), repmat(nc, nCat, 1), ...
    'VariableNames', {'session','category','nFrames','time_s','nSigFrames', ...
    'pctFramesSignificant','meanEnsemblePct','medianEnsemblePct','threshold','nActiveCells'});
S.pctFramesSignificant(nFr == 0) = NaN;
disp(S(:, 2:end))

% 6) QC: time spent in each raw behavior category (behavior samples)
rawNames = ["rest","motion","motion+whisk","vol. whisk","puff whisk","puff+motion"];
rawFrac  = arrayfun(@(c) 100 * mean(beh == c), 0:5);
fprintf('Behavior time (%% of recording): %s\n', strjoin(compose('%s %.1f', rawNames', rawFrac'), ', '));
fprintf('  of which true rest (> %g s) %.1f%%, transient rest %.1f%%\n', ...
    trueRestSec, 100 * mean(trueRest), 100 * mean(isRest & ~trueRest));

% 7) QC figure: ensemble trace + threshold, frame labels, raw behavior,
%     and the whisker / motion traces with the thresholds used in behaviorevents.m
tImg = ((1:len) - 0.5) * tmpres;
tBeh = ((1:numel(beh)) - 0.5) / Fs;

% whisker / motion traces and thresholds, if saved in behaviorcategory.mat
want = {'WSAccelerationM2','MTAccelerationM2','WSbaseline','MTbaseline'};
have = want(ismember(want, vars));
if isempty(have), Tr = struct(); else, Tr = load(bf, have{:}); end
hasWS = all(isfield(Tr, {'WSAccelerationM2','WSbaseline'}));
hasMT = all(isfield(Tr, {'MTAccelerationM2','MTbaseline'}));
if ~hasWS || ~hasMT
    fprintf('Whisker / motion traces or thresholds not found in behaviorcategory.mat (not plotted).\n');
end
nRow = 4 + 2 * hasWS + 2 * hasMT;

fig = figure('Color', 'w', 'Position', [60 60 1300 160 + 95 * nRow], 'Name', sessionName);
axs = gobjects(0);

ax1 = subplot(nRow, 1, [1 2]); hold(ax1, 'on'); axs(end+1) = ax1;
plot(ax1, tImg, pct, 'Color', [0.55 0.55 0.55]);
pSig = pct; pSig(~sig) = NaN;                       % significant frames in red
plot(ax1, tImg, pSig, 'r', 'LineWidth', 1.2);
yline(ax1, thr, '--k', sprintf('99.9th pct = %.1f%%', thr), 'LabelHorizontalAlignment', 'left');
yline(ax1, mean(shufPct(:)), ':', 'Color', [0.6 0.6 0.6]);
ylabel(ax1, '% cells active');
title(ax1, sprintf('%s  (%d cells, %d / %d frames significant)', sessionName, nc, nnz(sig), len), ...
    'Interpreter', 'none', 'FontWeight', 'normal');
box(ax1, 'off');

% frame labels used for the export (0 = no clear label)
ax2 = subplot(nRow, 1, 3); axs(end+1) = ax2;
imagesc(ax2, tImg, 1, frameCode);
colormap(ax2, [0.85 0.85 0.85; 0.25 0.45 0.85; 0.20 0.70 0.30; 0.95 0.60 0.10; 0.80 0.20 0.20; 0.55 0.20 0.65; 0.60 0.80 0.95]);
caxis(ax2, [-0.5 6.5]);
cb2 = colorbar(ax2); cb2.Ticks = 0:6;
cb2.TickLabels = ["unlabeled", catNames];
set(ax2, 'YTick', []); ylabel(ax2, 'Frame label');

% raw behavior category from behaviorcategory.mat (behavior sampling rate)
ax3 = subplot(nRow, 1, 4); axs(end+1) = ax3;
imagesc(ax3, tBeh, 1, beh);
colormap(ax3, [0.85 0.85 0.85; 0.95 0.60 0.10; 0.70 0.40 0.10; 0.20 0.70 0.30; 0.80 0.20 0.20; 0.55 0.20 0.65]);
caxis(ax3, [-0.5 5.5]);
cb3 = colorbar(ax3); cb3.Ticks = 0:5; cb3.TickLabels = rawNames;
set(ax3, 'YTick', []); ylabel(ax3, 'Raw category');

row = 5;
if hasWS                                            % whisker trace + threshold
    ax = subplot(nRow, 1, [row row+1]); hold(ax, 'on'); axs(end+1) = ax; row = row + 2;
    w = Tr.WSAccelerationM2(:)';
    plot(ax, ((1:numel(w)) - 0.5) / Fs, w, 'Color', [0.20 0.70 0.30]);
    yline(ax, Tr.WSbaseline, '--k', sprintf('whisker threshold = %g', Tr.WSbaseline), ...
        'LabelHorizontalAlignment', 'left');
    ylabel(ax, 'Whisker'); box(ax, 'off');
end
if hasMT                                            % motion trace + threshold
    ax = subplot(nRow, 1, [row row+1]); hold(ax, 'on'); axs(end+1) = ax;
    m = Tr.MTAccelerationM2(:)';
    plot(ax, ((1:numel(m)) - 0.5) / Fs, m, 'Color', [0.95 0.60 0.10]);
    yline(ax, Tr.MTbaseline, '--k', sprintf('motion threshold = %g', Tr.MTbaseline), ...
        'LabelHorizontalAlignment', 'left');
    ylabel(ax, 'Motion'); box(ax, 'off');
end
for k = 1:numel(axs)                                % expected puff windows (dashed blue)
    for p = puffOn
        xline(axs(k), p, ':', 'Color', [0 0 1], 'HandleVisibility', 'off');
        xline(axs(k), p + puffDur, ':', 'Color', [0 0 1], 'HandleVisibility', 'off');
    end
end
set(axs(1:end-1), 'XTickLabel', []); xlabel(axs(end), 'Time (s)');

drawnow; p2 = ax2.Position;                         % align all panels with the heatmaps
for k = 1:numel(axs), axs(k).Position([1 3]) = p2([1 3]); end
linkaxes(axs, 'x'); xlim(ax1, [0 max(tImg(end), tBeh(end))]);
savefig(fig, fullfile(folder, 'ensembleByBehavior_QC.fig'));

writetable(F, fullfile(folder, 'ensembleByBehavior_frames.csv'));
writetable(S, fullfile(folder, 'ensembleByBehavior_summary.csv'));
save(fullfile(folder, 'ensembleByBehavior.mat'), 'F', 'S', 'pct', 'sig', 'thr', ...
    'frameCode', 'catNames', 'tmpres', 'source');
end
