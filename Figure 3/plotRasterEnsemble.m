%% plotRasterEnsemble.m
% Representative figure for one session (run inside the session folder):
%   top    : raster of dF/F for every active cell (color scale fixed 0 - 1.5)
%   bottom : % of cells active over time with the significance threshold
%            (y axis fixed 0 - 80%); significant ensemble frames in red
%
% Data: matlab.mat (CalciumDX 'region': traces, onsets, offsets, timeres).
% Ensemble and threshold are the same as in ensembleByBehavior.m (source = 'calciumdx'):
% if ensembleByBehavior.mat is in the folder, its % active / threshold are used directly;
% otherwise they are recomputed the same way (circular shuffle x1000, 99.9th percentile).
%
% dF/F = (F - F0) / F0, F0 = running 10th percentile of F over 30 s.
% rasterMode 'activeDff' shows dF/F only while the cell is active (onset to offset);
% 'dff' shows the full dF/F.

clearvars

% Settings
rasterMode = 'activeDff';     % 'activeDff' or 'dff'
dffLim     = [0 1];         % raster color scale
ensLim     = [0 90];          % % cells active axis
sortCells  = 'none';   % 'firstActive' | 'mostActive' | 'none'
cmap       = jet(256);
showPuffs  = true;            % air-puff windows
puffOn     = [20 40 80 100 140 160 200 220 260 280]; puffDur = 5;
saveFig    = true;            % vector PDF in the current folder

% Load
S = load('matlab.mat', 'region'); region = S.region;
F  = double(region.traces);
[nc0, len] = size(F);
tmpres = region.timeres;
t = ((1:len) - 0.5) * tmpres;

B = false(nc0, len);                            % activity: onset -> offset
for c = 1:nc0
    on = region.onsets{c}; off = region.offsets{c};
    for e = 1:numel(on), B(c, on(e):off(e)) = true; end
end
act = any(B, 2);                                % active cells only (as in the ensemble analysis)
F = F(act, :); B = B(act, :); nc = nnz(act);

% dF/F
win = max(3, round(30 / tmpres));
F0  = movingPrctile(F, win, 10);
dff = (F - F0) ./ F0;
if strcmpi(rasterMode, 'activeDff'), R = dff .* B; else, R = dff; end

switch sortCells
    case 'firstActive'
        [~, first] = max(B, [], 2); [~, o] = sort(first);
    case 'mostActive'
        [~, o] = sort(sum(B, 2), 'descend');
    otherwise
        o = 1:nc;
end
R = R(o, :);

% Ensemble (% active) and threshold
if isfile('ensembleByBehavior.mat')
    E = load('ensembleByBehavior.mat', 'pct', 'sig', 'thr', 'source');
    if isfield(E, 'source') && ~strcmpi(E.source, 'calciumdx')
        warning('ensembleByBehavior.mat was made with source = %s; recomputing from matlab.mat.', E.source);
        E = [];
    end
else
    E = [];
end
if isempty(E)
    pct = mean(B, 1) * 100;
    rng(1); nShuffle = 1000;
    shufPct = zeros(nShuffle, len);
    rows = repmat((1:nc)', 1, len); cols = 0:len-1;
    for s = 1:nShuffle
        lag = randi(len, nc, 1) - 1;
        idx = mod(cols - lag, len) + 1;
        shufPct(s, :) = mean(B(rows + (idx - 1) * nc), 1) * 100;
    end
    thr = prctile(shufPct(:), 99.9);
    sig = pct > thr;
else
    pct = E.pct; sig = E.sig; thr = E.thr;
end
fprintf('%d active cells, threshold = %.1f%% of cells, %d significant frames\n', nc, thr, nnz(sig));

% Figure
[~, sessionName] = fileparts(pwd);
fig = figure('Color', 'w', 'Position', [80 80 1000 560], 'Name', sessionName);

ax1 = subplot(3, 1, [1 2]);
imagesc(ax1, t, 1:nc, R);
colormap(ax1, cmap); caxis(ax1, dffLim);
cb = colorbar(ax1); cb.Label.String = '\DeltaF/F'; cb.Ticks = dffLim(1):0.5:dffLim(2);
ylabel(ax1, 'Cells'); set(ax1, 'XTickLabel', [], 'TickDir', 'out', 'YDir', 'normal');
title(ax1, sessionName, 'Interpreter', 'none', 'FontWeight', 'normal');

ax2 = subplot(3, 1, 3); hold(ax2, 'on');
if showPuffs
    for p = puffOn
        patch(ax2, [p p+puffDur p+puffDur p], [ensLim(1) ensLim(1) ensLim(2) ensLim(2)], ...
            [0.85 0.9 1], 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
end
plot(ax2, t, pct, 'Color', [0.4 0.4 0.4], 'LineWidth', 0.8);
pS = pct; pS(~sig) = NaN;
plot(ax2, t, pS, 'r', 'LineWidth', 1.2);
yline(ax2, thr, '--k', 'LineWidth', 1);
ylim(ax2, ensLim); xlim(ax2, [0 t(end) + tmpres / 2]);
ylabel(ax2, '% cells active'); xlabel(ax2, 'Time (s)');
set(ax2, 'TickDir', 'out'); box(ax2, 'off');

drawnow; p1 = ax1.Position; p2 = ax2.Position;      % same width for both panels
ax2.Position = [p1(1) p2(2) p1(3) p2(4)];
linkaxes([ax1 ax2], 'x');

if saveFig
    exportgraphics(fig, sprintf('%s_raster_ensemble.pdf', sessionName), 'ContentType', 'vector');
    fprintf('Saved %s_raster_ensemble.pdf\n', sessionName);
end

%% ------------------------------------------
function P = movingPrctile(X, win, q)
% running q-th percentile along time (columns), centered window of win frames
    [n, len] = size(X); P = zeros(n, len); h = floor(win / 2);
    for j = 1:len
        a = max(1, j - h); b = min(len, j + h);
        P(:, j) = prctile(X(:, a:b), q, 2);
    end
end
