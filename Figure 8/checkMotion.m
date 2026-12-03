%% checkMotion.m
% Step 1 (manual): run this from inside ONE session folder (the folder that has
%   matlab.mat and *Mresults.mat). Set the motion threshold by hand and save
%   motionChecked.mat in the same folder.
%
%   Two trace options (switch with 'Change settings'):
%   - 'clean' : threshold on the cleaned motion score z (see motionClean.m:
%               duplicate frames filled, 1-2 frame spikes removed, baseline drift
%               removed, divided by local noise). Bouts < 0.2 s are dropped.
%   - 'raw'   : threshold directly on the raw displacement from *Mresults.mat,
%               with no filtering. Only gaps < 0.5 s are merged (needed because
%               duplicate video frames give ~0 displacement inside movements).
%   - Puff trials with bad video can be excluded by trial number.

puffOn  = [20 40 80 100 140 160 200 220 260 280];   % s (from imaging/video start)
puffDur = 5;                                         % s
mode    = 'clean';                                   % 'clean' or 'raw'
thrClean = 5;                                        % starting threshold on z

fp = pwd;                                            % current folder = this session
[~, folderName] = fileparts(fp);
out = fullfile(fp, 'motionChecked.mat');

m = dir(fullfile(fp, '*Mresults.mat'));
m = m(~startsWith({m.name}, '._'));                
if isempty(m)
    error('No *Mresults.mat in the current folder: %s', fp);
elseif numel(m) > 1
    warning('Several Mresults files, using the first one (%s)', m(1).name);
end
M  = load(fullfile(fp, m(1).name), 'displacement', 'samplingRate', 'n', 'motion_bin');
Fs = double(M.samplingRate);
nVid = double(M.n);                                  % number of video frames
D  = double(M.displacement(:)');
thrRaw = 2 * median(D(D > 0.2*median(D)));           % starting raw threshold: 2x resting level

if exist(out, 'file')
    prev = load(out);
    redo = questdlg(sprintf('motionChecked.mat already exists (thr = %g). Redo?', prev.thr), ...
        folderName, 'Redo', 'Cancel', 'Cancel');
    if ~strcmp(redo, 'Redo'), disp('Cancelled.'); return; end
    if isfield(prev, 'mode'), mode = prev.mode; end  % start from the previous settings
    if strcmp(mode, 'raw'), thrRaw = prev.thr; else, thrClean = prev.thr; end
end

% clean once; only the mode / threshold change in the loop
[z, x, base] = motionClean(D, Fs);
t  = (1:numel(D)) / Fs + 1/Fs;                       % displacement(i) = change from frame i to i+1
tv = (1:nVid) / Fs;

while true
    if strcmp(mode, 'raw')
        thr = thrRaw; sig = D;  sigName = 'raw displacement';
        mo  = boutCleanup(D > thr, Fs, false);
    else
        thr = thrClean; sig = z; sigName = 'motion score (z)';
        mo  = boutCleanup(z > thr, Fs, true);
    end
    motion = false(1, nVid);                         % motion per video frame
    motion(2:numel(mo)+1) = mo;
    trialSec = arrayfun(@(on) sum(motion(tv >= on & tv < on+puffDur))/Fs, puffOn);

    fig = figure(101); clf(fig); set(fig, 'Color', 'w', 'Name', folderName);

    % top: raw vs. cleaned displacement and the baseline removed in 'clean' mode
    ax1 = subplot(3,1,1); hold(ax1,'on');
    ylTop = [0 prctile(x, 99.5)*1.2];
    shadePuffs(ax1, puffOn, puffDur, ylTop, true);
    plot(ax1, t, D, 'Color', [.8 .8 .8]);
    plot(ax1, t, x, 'b');
    plot(ax1, t, base, 'r', 'LineWidth', 1.5);
    ylim(ax1, ylTop); ylabel(ax1, 'displacement');
    legend(ax1, {'raw','cleaned','baseline'}, 'Location','northeast'); legend(ax1,'boxoff');
    title(ax1, sprintf('%s   [mode: %s]', folderName, mode), 'Interpreter','none');

    % middle: the trace being thresholded
    ax2 = subplot(3,1,2); hold(ax2,'on');
    ylMid = [min(0, prctile(sig,0.5)) max(prctile(sig, 99.5), thr*2)];
    shadePuffs(ax2, puffOn, puffDur, ylMid, false);
    plot(ax2, t, sig, 'k');
    yline(ax2, thr, 'r--', sprintf('thr = %g', thr));
    ylim(ax2, ylMid); ylabel(ax2, sigName);

    % bottom: motion with this threshold (red) vs. automatic Mresults result (gray)
    ax3 = subplot(3,1,3); hold(ax3,'on');
    shadePuffs(ax3, puffOn, puffDur, [0 2.2], false);
    plot(ax3, tv, double(motion)+1, 'r');
    if isfield(M, 'motion_bin')                      % reference: automatic detection from Mresults
        plot(ax3, (1:numel(M.motion_bin))/Fs, double(M.motion_bin), 'Color', [.5 .5 .5]);
    end
    ylim(ax3, [0 2.2]); xlabel(ax3, 'time (s)');
    yticks(ax3, [0.5 1.5]); yticklabels(ax3, {'Mresults auto','this threshold'});
    title(ax3, ['motion (s) per puff: ' sprintf('%d:%.1f  ', [1:numel(puffOn); trialSec])]);
    linkaxes([ax1 ax2 ax3], 'x'); xlim(ax1, [0 nVid/Fs]);

    choice = questdlg(sprintf('[%s] threshold = %g, moving %.1f%% of the time', ...
        mode, thr, mean(motion)*100), folderName, 'Save', 'Change settings', 'Cancel', 'Save');
    switch choice
        case 'Save'
            ex = inputdlg('Puff numbers to exclude (e.g. 3 7; leave empty for none)', ...
                'Exclude', [1 50], {''});
            excludeTrials = [];
            if ~isempty(ex), excludeTrials = str2num(ex{1}); end 
            trace = sig; source = m(1).name;
            save(out, 'motion', 'Fs', 'thr', 'mode', 'excludeTrials', 'trace', 't', ...
                 'puffOn', 'puffDur', 'source');
            fprintf('%s : saved motionChecked.mat (%s, thr = %g, moving %.1f%%)\n', ...
                folderName, mode, thr, mean(motion)*100);
            break
        case 'Change settings'
            v = inputdlg({'trace (clean or raw):', 'threshold:'}, 'Settings', [1 40], ...
                {mode, num2str(thr)});
            if isempty(v), continue; end
            newMode = lower(strtrim(v{1}));
            if ~ismember(newMode, {'clean','raw'})
                warndlg('Trace must be "clean" or "raw".'); continue
            end
            newThr = str2double(v{2});
            if ~strcmp(newMode, mode)                % switching mode: keep that mode's own threshold
                mode = newMode;                      % unless a new number was typed
                if newThr ~= thr && ~isnan(newThr)
                    if strcmp(mode,'raw'), thrRaw = newThr; else, thrClean = newThr; end
                end
            elseif ~isnan(newThr)
                if strcmp(mode,'raw'), thrRaw = newThr; else, thrClean = newThr; end
            end
        otherwise
            disp('Cancelled, nothing saved.');
            break
    end
end

function shadePuffs(ax, puffOn, puffDur, yl, numbered)
% shade puff windows (and optionally number them) on an axis
for k = 1:numel(puffOn)
    patch(ax, puffOn(k)+[0 puffDur puffDur 0], yl([1 1 2 2]), [0.8 0.9 1], 'EdgeColor','none');
    if numbered
        text(ax, puffOn(k)+puffDur/2, yl(2), num2str(k), 'HorizontalAlignment','center', ...
             'VerticalAlignment','top', 'FontWeight','bold');
    end
end
end
