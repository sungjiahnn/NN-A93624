%% qcEnsembleStates.m
% One QC figure per session: the ensemble trace with its significance threshold, the
% behavior labels used by run_ensembleStates.m, and the whisker / body traces with the
% thresholds chosen in behaviorevents.m - all on the same time axis.
%
% Use it to check whether a mouse that has no events in a state really had no ensembles
% there, or whether the behavior thresholds put the session in the wrong state.
%
% Panels (top to bottom):
%   1 % of cells active per imaging frame; red = significant frames; dashed = threshold
%   2 behavior label per imaging frame (the 6 states; grey = no clear label)
%   3 raw category from behaviorcategory.mat (0-5)
%   4 whisker motion in SD above rest, with the threshold used
%   5 body motion in SD above rest, with the threshold used
%
% Output per session folder: ensembleStates_QC.fig and .png
% Printed at the end: significant frames per state per session, with the states that have none.
%
% Needs parseSessionFolders.m and ensembleStateSession.m

clearvars; close all

%% Settings 
opt.pctl          = 99.9;
opt.nShuffle      = 1000;
opt.seed          = 1;
opt.excludeSilent = true;
opt.trueRestSec   = 3;
opt.minFrac       = 0.5;
savePng   = true;
closeAfter = true;     % false = leave every figure open (only for a few sessions)

% Sessions
root = uigetdir(pwd, 'Select the parent folder');
if isequal(root, 0), return; end
meta = parseSessionFolders(root);

summary = table();
for i = 1:height(meta)
    bf = fullfile(meta.folderPath{i}, 'behaviorcategory.mat');
    if ~isfile(bf)
        warning('%s : no behaviorcategory.mat, skipping', meta.folder{i});
        continue
    end
    fprintf('[%d/%d] %s\n', i, height(meta), meta.folder{i});
    [st, ~, ss] = ensembleStateSession(meta.file{i}, opt);   % st: one row per state

    % Data for the behavior panels
    B = load(bf);
    beh = B.category(:)';
    if isfield(B, 'samplingRate'), Fs = B.samplingRate; else, Fs = numel(beh) / ss.durImg; end
    tBeh = ((1:numel(beh)) - 0.5) / Fs;
    tImg = ((1:numel(ss.pct)) - 0.5) * ss.tmpres;

    hasZ = isfield(B, 'whiskZ') && isfield(B, 'bodyZ') && isfield(B, 'settings');
    nRow = 4 + 2 * hasZ;

    % Figure
    fig = figure('Color', 'w', 'Position', [40 40 1400 150 + 110 * nRow], ...
        'Name', meta.folder{i}, 'Visible', 'on');
    axs = gobjects(0);

    ax = subplot(nRow, 1, [1 2]); hold(ax, 'on'); axs(end+1) = ax; 
    plot(ax, tImg, ss.pct, 'Color', [0.55 0.55 0.55]);
    pSig = ss.pct; pSig(~ss.sig) = NaN;
    plot(ax, tImg, pSig, 'r', 'LineWidth', 1.2);
    yline(ax, ss.threshold, '--k', sprintf('%.4g th pct = %.1f%%', opt.pctl, ss.threshold), ...
        'LabelHorizontalAlignment', 'left');
    ylabel(ax, '% cells active'); box(ax, 'off');
    title(ax, sprintf('%s   (%d cells, %d of %d frames significant)', meta.folder{i}, ...
        ss.nCells, nnz(ss.sig), numel(ss.pct)), 'Interpreter', 'none', 'FontWeight', 'normal');

    ax = subplot(nRow, 1, 3); axs(end+1) = ax; 
    imagesc(ax, tImg, 1, ss.frameCode);
    colormap(ax, [0.85 0.85 0.85; 0.25 0.45 0.85; 0.20 0.70 0.30; 0.60 0.80 0.95; ...
        0.95 0.60 0.10; 0.80 0.20 0.20; 0.55 0.20 0.65]);
    clim(ax, [-0.5 6.5]);
    cb = colorbar(ax); cb.Ticks = 0:6; cb.TickLabels = ["unlabeled", ss.catNames];
    set(ax, 'YTick', []); ylabel(ax, 'State');

    ax = subplot(nRow, 1, 4); axs(end+1) = ax; 
    imagesc(ax, tBeh, 1, beh);
    colormap(ax, [0.85 0.85 0.85; 0.95 0.60 0.10; 0.70 0.40 0.10; 0.20 0.70 0.30; ...
        0.80 0.20 0.20; 0.55 0.20 0.65]);
    clim(ax, [-0.5 5.5]);
    cb = colorbar(ax); cb.Ticks = 0:5;
    cb.TickLabels = ["rest","motion","motion+whisk","vol. whisk","puff whisk","puff+motion"];
    set(ax, 'YTick', []); ylabel(ax, 'Category');

    if hasZ
        ax = subplot(nRow, 1, 5); hold(ax, 'on'); axs(end+1) = ax; 
        plot(ax, tBeh, B.whiskZ, 'Color', [0.20 0.70 0.30]);
        yline(ax, B.settings.whiskK, '--k', sprintf('whisker threshold = %g SD', B.settings.whiskK), ...
            'LabelHorizontalAlignment', 'left');
        ylabel(ax, 'Whisker (SD)'); box(ax, 'off');

        ax = subplot(nRow, 1, 6); hold(ax, 'on'); axs(end+1) = ax; 
        plot(ax, tBeh, B.bodyZ, 'Color', [0.95 0.60 0.10]);
        yline(ax, B.settings.motionK, '--k', sprintf('body threshold = %g SD', B.settings.motionK), ...
            'LabelHorizontalAlignment', 'left');
        ylabel(ax, 'Body (SD)'); box(ax, 'off');
    else
        fprintf('  (behaviorcategory.mat has no whiskZ / bodyZ: threshold panels left out)\n');
    end

    set(axs(1:end-1), 'XTickLabel', []); xlabel(axs(end), 'Time (s)');
    drawnow; pos = axs(2).Position;                  % align all panels with the heatmaps
    for k = 1:numel(axs), axs(k).Position([1 3]) = pos([1 3]); end
    linkaxes(axs, 'x'); xlim(axs(1), [0 max(tImg(end), tBeh(end))]);

    savefig(fig, fullfile(meta.folderPath{i}, 'ensembleStates_QC.fig'));
    if savePng
        exportgraphics(fig, fullfile(meta.folderPath{i}, 'ensembleStates_QC.png'), 'Resolution', 150);
    end
    if closeAfter, close(fig); end

    % Summary row: time and events per state
    st.session  = repmat(meta.folder(i), height(st), 1);
    st.mouse    = repmat(meta.mouse(i),  height(st), 1);
    st.group    = repmat(meta.group(i),  height(st), 1);
    summary = [summary; st]; 
end

if isempty(summary), error('No session had behaviorcategory.mat.'); end

% Which session / state combinations have no events, and how much time they had
fprintf('\n===== Time per state (s) =====\n');
disp(unstack(summary(:, {'session','state','timeSec'}), 'timeSec', 'state'))
fprintf('===== Significant frames per state =====\n');
disp(unstack(summary(:, {'session','state','nSigFrames'}), 'nSigFrames', 'state'))

empty = summary(summary.nSigFrames == 0, {'session','mouse','group','state','timeSec'});
fprintf('===== No significant ensemble frame (check the QC figure for these) =====\n');
disp(sortrows(empty, {'state','timeSec'}))
fprintf(['A state with plenty of time but no significant frames is a real absence of ' ...
    'ensembles; one with almost no time means the behavior threshold put the session ' ...
    'elsewhere.\n']);

writetable(summary, fullfile(root, 'ensembleStates_QC_summary.csv'));
fprintf('Saved ensembleStates_QC_summary.csv and one QC figure per session folder.\n');
