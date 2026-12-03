%% couplingSession.m
% Step 1 of the ensemble - vessel coupling analysis. Run INSIDE one session folder
% (date_mouseID_genotype_etc). Check the plot, adjust settings or override scores,
% then save. When every session is saved, run couplingGroup.m on the parent folder.
%
% Needs in the folder:
%   matlab.mat   CalciumDX 'region' (traces, onsets, offsets, timeres)
%   Vessel1.mat  'diameter' (one value per imaging frame; resampled if the length differs)
%   ensembleByBehavior.mat (optional): if made with source = calciumdx, its % active,
%                significant frames and threshold are used 
%   behaviorcategory.mat (optional; or motionChecked.mat): motion / whisking shown on the plot
%
% Ensemble: % of active cells per frame; threshold = 99.9th percentile of the pooled
%   circular-shuffle distribution (1000 shuffles).
% Ensemble event: run of consecutive significant frames (gaps < mergeGapSec merged).
%   peak = max % active; aucAbove = area of (% active - threshold), % x s;
%   aucTotal = area of % active, % x s; puffEvoked = overlaps a puff window
%   (puff onset to offset + puffRespSec).
% Vessel: low-pass 0.7 Hz; baseline = median of the lowest 30%; % change = (d/base - 1)*100.
%   dDiam = max % change from event start to event end + vesselLagSec, minus the mean in
%   the preSec before the event. dilated = dDiam >= dilationThr (auto, can be overridden).
%   ratio = dDiam / peak.
% Puffs: ensemble = any significant frame in the puff window.
%
% Saves in the folder: coupling_session.mat, coupling_events.csv, coupling_puffs.csv,
%                      coupling_plot.fig / .pdf

clearvars

% Settings
S.vesselFile   = 'Vessel1.mat';  S.vesselVar = 'diameter';
S.puffOn       = [20 40 80 100 140 160 200 220 260 280];   % s, from imaging start
S.puffDur      = 5;       % s
S.puffOffset   = 0;       % s, shift all puffs if they are offset from the imaging start
S.puffRespSec  = 2;       % s after puff offset still counted as puff-evoked
S.mergeGapSec  = 0.5;     % merge events separated by a shorter gap
S.vesselLagSec = 3;       % s after event end included in the vessel response
S.preSec       = 2;       % s before the event used as vessel baseline
S.dilationThr  = 2;       % % diameter change counted as dilation (auto score)
S.ylimEns      = [0 80];  % % cells active axis

folder = pwd;
[~, session] = fileparts(folder);
[mouse, genotype] = parseName(session);
fprintf('Session %s: mouse %s, %s\n', session, mouse, genotype);

% Load
R = load(fullfile(folder, 'matlab.mat'), 'region'); region = R.region;
V = load(fullfile(folder, S.vesselFile), S.vesselVar); diamRaw = double(V.(S.vesselVar)(:))';
[pct0, sig0, thr, src] = getEnsemble(folder, region);
beh = getBehavior(folder);           % motion / whisking for the plot
fprintf('Ensemble: %s, threshold = %.1f%% of cells\n', src, thr);

% Analyze
override = struct('notDilated', [], 'dilated', [], 'exclude', []);
while true
    A = analyze(region, diamRaw, pct0, sig0, thr, S, override);
    fig = plotSession(A, S, session, beh);
    choice = questdlg(sprintf(['%d events (%d puff-evoked), %d / %d puffs with an ensemble.\n' ...
        '* on the diameter plot = dilated. Save these results?'], height(A.E), ...
        nnz(A.E.puffEvoked), nnz(A.P.ensemble), height(A.P)), 'Check', ...
        'Save', 'Change settings / scores', 'Cancel', 'Save');
    switch choice
        case 'Save'
            break
        case 'Change settings / scores'
            prompt = {'Puff offset (s)', 'Dilation threshold (%)', 'Vessel lag after event (s)', ...
                'Baseline before event (s)', 'Merge gap (s)', ...
                'Override: events NOT dilated (event #s)', 'Override: events dilated (event #s)', ...
                'Exclude events (event #s)'};
            def = {num2str(S.puffOffset), num2str(S.dilationThr), num2str(S.vesselLagSec), ...
                num2str(S.preSec), num2str(S.mergeGapSec), num2str(override.notDilated), ...
                num2str(override.dilated), num2str(override.exclude)};
            a = inputdlg(prompt, 'Settings / scores', [1 50], def);
            if isempty(a), continue; end
            S.puffOffset = str2double(a{1}); S.dilationThr = str2double(a{2});
            S.vesselLagSec = str2double(a{3}); S.preSec = str2double(a{4});
            S.mergeGapSec = str2double(a{5});
            override.notDilated = str2num(a{6}); override.dilated = str2num(a{7});
            override.exclude = str2num(a{8});
            fprintf('Note: event numbers can change if the merge gap is changed.\n');
            close(fig);
        otherwise
            fprintf('Not saved.\n'); return
    end
end

% Save
E = A.E; P = A.P; trace = rmfield(A, {'E','P'});
checked = true; savedOn = datetime('now');
save(fullfile(folder, 'coupling_session.mat'), 'E', 'P', 'trace', 'S', 'override', ...
    'session', 'mouse', 'genotype', 'thr', 'src', 'checked', 'savedOn');
writetable(E, fullfile(folder, 'coupling_events.csv'));
writetable(P, fullfile(folder, 'coupling_puffs.csv'));
savefig(fig, fullfile(folder, 'coupling_plot.fig'));
exportgraphics(fig, fullfile(folder, 'coupling_plot.pdf'), 'ContentType', 'vector');
fprintf('Saved coupling_session.mat, CSVs and plot in %s\n', folder);

%% ===================== local functions =====================
function [mouse, genotype] = parseName(name)
% the genotype / lev / a depth; genotype = token WT or PS19
    tok = strsplit(name, '_'); rest = tok(2:end);
    genotype = '?';
    if any(strcmpi(rest, 'PS19')), genotype = 'PS19'; elseif any(strcmpi(rest, 'WT')), genotype = 'WT'; end
    known = ismember(lower(rest), {'wt','ps19','lev'}) | ...
            ~cellfun(@isempty, regexpi(rest, '^\d+(\.\d+)?um', 'once'));
    cand = rest(~known);
    if isempty(cand), mouse = '?'; else, mouse = cand{1}; end
end

function [pct, sig, thr, src] = getEnsemble(folder, r)
% use ensembleByBehavior.mat (calciumdx) if available, otherwise compute
    ef = fullfile(folder, 'ensembleByBehavior.mat');
    if isfile(ef)
        W = whos('-file', ef);
        if ismember('source', {W.name})
            Q = load(ef, 'source', 'pct', 'sig', 'thr');
            if strcmpi(Q.source, 'calciumdx')
                pct = Q.pct(:)'; sig = logical(Q.sig(:)'); thr = Q.thr;
                src = 'ensembleByBehavior.mat'; return
            end
        end
    end
    nc0 = numel(r.contours); len = size(r.traces, 2);
    B = false(nc0, len);
    for c = 1:nc0
        on = r.onsets{c}; off = r.offsets{c};
        for e = 1:numel(on), B(c, on(e):off(e)) = true; end
    end
    B = B(any(B, 2), :); nc = size(B, 1);
    pct = mean(B, 1) * 100;
    rng(1); shuf = zeros(1000, len);
    rows = repmat((1:nc)', 1, len); cols = 0:len-1;
    for s = 1:1000
        lag = randi(len, nc, 1) - 1;
        shuf(s, :) = mean(B(rows + mod(cols - lag, len) * nc), 1) * 100;
    end
    thr = prctile(shuf(:), 99.9); sig = pct > thr; src = 'recomputed from matlab.mat';
end

function A = analyze(r, diamRaw, pct, sig, thr, S, ov)
    len = size(r.traces, 2); dt = r.timeres; t = ((1:len) - 0.5) * dt;
    puffOn = S.puffOn + S.puffOffset;

    % events (merge short gaps)
    gap = round(S.mergeGapSec / dt);
    on = find(diff([0 sig]) == 1); off = find(diff([sig 0]) == -1);
    for i = 1:numel(on) - 1
        if on(i+1) - off(i) - 1 < gap, sig(off(i)+1 : on(i+1)-1) = true; end
    end
    on = find(diff([0 sig]) == 1); off = find(diff([sig 0]) == -1); nE = numel(on);

    % vessel % change
    d = diamRaw;
    if numel(d) ~= len, d = interp1(linspace(0,1,numel(d)), d, linspace(0,1,len), 'linear'); end
    lp = designfilt('lowpassiir', 'FilterOrder', 4, 'HalfPowerFrequency', 0.7, ...
        'DesignMethod', 'butter', 'SampleRate', 1 / dt);
    df = filtfilt(lp, fillmissing(d, 'linear'));
    sv = sort(df); base = median(sv(1:round(0.3 * numel(sv))));
    dPct = (df / base - 1) * 100;

    % per event
    inPuff = false(1, len);
    for p = puffOn, inPuff(t >= p & t < p + S.puffDur + S.puffRespSec) = true; end
    nPre = round(S.preSec / dt); nLag = round(S.vesselLagSec / dt);
    peak = nan(nE,1); aucAbove = nan(nE,1); aucTotal = nan(nE,1); dDiam = nan(nE,1);
    puffEvoked = false(nE,1);
    for i = 1:nE
        w = on(i):off(i);
        peak(i) = max(pct(w));
        aucAbove(i) = sum(max(pct(w) - thr, 0)) * dt;
        aucTotal(i) = sum(pct(w)) * dt;
        puffEvoked(i) = any(inPuff(w));          % any overlap with a puff window
        pre = max(1, on(i) - nPre) : on(i) - 1;
        if ~isempty(pre)
            dDiam(i) = max(dPct(on(i) : min(len, off(i) + nLag))) - mean(dPct(pre));
        end
    end
    event = (1:nE)';
    dilatedAuto = dDiam >= S.dilationThr;
    dilated = dilatedAuto;
    dilated(intersect(ov.notDilated, event)) = false;
    dilated(intersect(ov.dilated, event))    = true;
    excluded = false(nE,1); excluded(intersect(ov.exclude, event)) = true;
    E = table(event, t(on)', t(off)', (off - on + 1)' * dt, peak, aucAbove, aucTotal, puffEvoked, ...
        dDiam, dilatedAuto, dilated, dDiam ./ peak, excluded, 'VariableNames', {'event','start_s', ...
        'end_s','duration_s','peak','aucAbove','aucTotal','puffEvoked','dDiam','dilatedAuto', ...
        'dilated','ratio','excluded'});

    % per puff
    nP = numel(puffOn); ensemble = false(nP,1); peakPct = nan(nP,1); dDiamPuff = nan(nP,1);
    for j = 1:nP
        w = t >= puffOn(j) & t < puffOn(j) + S.puffDur + S.puffRespSec;
        if ~any(w), continue; end
        ensemble(j) = any(sig(w)); peakPct(j) = max(pct(w));
        pre = t >= puffOn(j) - S.preSec & t < puffOn(j);
        if any(pre), dDiamPuff(j) = max(dPct(w)) - mean(dPct(pre)); end
    end
    P = table((1:nP)', puffOn(:), ensemble, peakPct, dDiamPuff, ...
        'VariableNames', {'puff','onset_s','ensemble','peakPct','dDiam'});

    A = struct('E', E, 'P', P, 't', t, 'pct', pct, 'sig', sig, 'thr', thr, 'dPct', dPct, ...
        'on', on, 'off', off, 'dt', dt, 'puffOn', puffOn);
end

function fig = plotSession(A, S, name, beh)
    t = A.t; dt = A.dt; E = A.E;
    fig = figure('Color', 'w', 'Position', [60 60 1300 720], 'Name', name);

    ax1 = subplot(6, 1, [1 2]); hold(ax1, 'on');                  % puffs, motion, whisking, events
    for p = A.puffOn
        patch(ax1, [p p+S.puffDur p+S.puffDur p], [3.1 3.1 3.9 3.9], [0.3 0.5 1], 'EdgeColor', 'none');
    end
    if ~isempty(beh)
        drawBouts(ax1, beh.t, beh.motion, [2.1 2.9], [0.95 0.6 0.1]);
        if ~isempty(beh.whisk), drawBouts(ax1, beh.t, beh.whisk, [1.1 1.9], [0.2 0.7 0.3]); end
    end
    for i = 1:height(E)
        c = [0.85 0.2 0.2]; if E.puffEvoked(i), c = [0.55 0.2 0.65]; end
        if E.excluded(i), c = [0.75 0.75 0.75]; end
        patch(ax1, [E.start_s(i) E.end_s(i)+dt E.end_s(i)+dt E.start_s(i)], [0.1 0.1 0.9 0.9], c, ...
            'EdgeColor', 'none');
        text(ax1, E.start_s(i), 0.95, num2str(i), 'FontSize', 7, 'VerticalAlignment', 'bottom');
    end
    set(ax1, 'YTick', [0.5 1.5 2.5 3.5], 'YTickLabel', {'Ensemble','Whisking','Motion','Air puff'}, ...
        'XTickLabel', []);
    ylim(ax1, [0 4.2]);
    title(ax1, sprintf('%s   (red = spontaneous, purple = puff-evoked, grey = excluded)', name), ...
        'Interpreter', 'none', 'FontWeight', 'normal');

    ax2 = subplot(6, 1, [3 4]); hold(ax2, 'on');              % ensemble %
    plot(ax2, t, A.pct, 'Color', [0.45 0.45 0.45]);
    ps = A.pct; ps(~A.sig) = NaN; plot(ax2, t, ps, 'r', 'LineWidth', 1.2);
    yline(ax2, A.thr, '--k');
    ylabel(ax2, '% cells active'); ylim(ax2, S.ylimEns); set(ax2, 'XTickLabel', []); box(ax2, 'off');

    ax3 = subplot(6, 1, [5 6]); hold(ax3, 'on');              % diameter
    yl = [min(A.dPct) max(A.dPct)] + [-1 1] * 0.08 * (max(A.dPct) - min(A.dPct));
    for i = 1:height(E)
        patch(ax3, [E.start_s(i) E.end_s(i)+dt E.end_s(i)+dt E.start_s(i)], yl([1 1 2 2]), ...
            [1 0.85 0.85], 'EdgeColor', 'none');
        mk = ''; if E.dilated(i), mk = '*'; end
        text(ax3, E.start_s(i), yl(2), sprintf('%d%s', i, mk), 'FontSize', 7, 'VerticalAlignment', 'top');
    end
    plot(ax3, t, A.dPct, 'b', 'LineWidth', 1.2);
    ylim(ax3, yl); ylabel(ax3, 'Diameter change (%)'); xlabel(ax3, 'Time (s)'); box(ax3, 'off');
    title(ax3, sprintf('* = dilated (auto >= %g%%, plus overrides)', S.dilationThr), ...
        'FontWeight', 'normal', 'FontSize', 8);

    drawnow; p2 = ax2.Position;
    for a = [ax1 ax3], a.Position([1 3]) = p2([1 3]); end
    linkaxes([ax1 ax2 ax3], 'x'); xlim(ax2, [0 t(end) + dt]);
end

function beh = getBehavior(folder)
% motion / whisking over time from behaviorcategory.mat (category: 0 rest, 1 motion,
% 2 motion+whisk, 3 whisk, 4 puff whisk, 5 puff+motion); else motionChecked.mat (motion only)
    beh = [];
    bf = fullfile(folder, 'behaviorcategory.mat');
    if isfile(bf)
        W = whos('-file', bf); v = {W.name};
        C = load(bf, 'category'); c = C.category(:)';
        if ismember('samplingRate', v), Q = load(bf, 'samplingRate'); Fs = Q.samplingRate;
        else, Fs = numel(c) / 300; end
        beh.t = ((1:numel(c)) - 0.5) / Fs;
        beh.motion = ismember(c, [1 2 5]);
        beh.whisk  = ismember(c, [2 3 4 5]);
        fprintf('Behavior from behaviorcategory.mat (%.1f Hz)\n', Fs);
        return
    end
    mf = fullfile(folder, 'motionChecked.mat');
    if isfile(mf)
        Q = load(mf, 'motion', 'Fs');
        beh.t = ((1:numel(Q.motion)) - 0.5) / Q.Fs;
        beh.motion = logical(Q.motion(:)'); beh.whisk = [];
        fprintf('Motion from motionChecked.mat (no whisking)\n');
        return
    end
    fprintf('No behaviorcategory.mat / motionChecked.mat: behavior not shown\n');
end

function drawBouts(ax, t, mask, yy, col)
% draw each run of true values in mask as a bar between yy(1) and yy(2)
    on = find(diff([0 mask]) == 1); off = find(diff([mask 0]) == -1);
    for i = 1:numel(on)
        patch(ax, [t(on(i)) t(off(i)) t(off(i)) t(on(i))], yy([1 1 2 2]), col, 'EdgeColor', 'none');
    end
end
