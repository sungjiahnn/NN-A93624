%% Vessel diameter trace analysis: WT/PS19 x Sal/Lev
%
% Excel file has two sheets:
%   Sheet 1 : 30-second stimulation
%   Sheet 2 : 5-second stimulation
%
% Header row:
%   mouseID, genotype (WT/PS19), treatment (sal/lev), baseline,
%   ...then time-series diameter columns with time (in seconds) as headers.
%
% What this script does:
%   1. Loads both sheets.
%   2. Baseline control check: boxplot of baseline diameter across
%      WT-sal / WT-lev / PS19-sal / PS19-lev, group mean +/- SE (um),
%      2-way ANOVA and LME (genotype x treatment, mouse random effect,
%      Satterthwaite df).
%   3. Time-trace plots (one per stim duration): mean +/- SE for the
%      4 groups, with shaded SE bands and Stim ON/OFF vertical lines.

clear; clc; close all;

%% USER SETTINGS
filename         = '202606functionalH_Lev.xlsx';  
sheet30          = 1;                      % sheet with 30-sec stim
sheet5           = 2;                      % sheet with 5-sec stim
col_trace_start_30 = 12;                   % first time-series column (30-sec sheet)
col_trace_start_5  = 10;                   % first time-series column (5-sec sheet)
stimOnsetSec_30  = 15;                     % t=0 is stim onset; subtract this
stimOnsetSec_5   = 10;

% Trace normalization:
%   'raw' - plot raw diameter (um)
%   'pct' - plot % change from each trial's own baseline
normalizeMode    = 'pct';

% Post-stim analysis window (used for boxchart + stats).
% Defaults to during-stim window (0 to stimDur)
winStart_30 = 0;    winEnd_30 = 30;
winStart_5  = 0;    winEnd_5  = 5;

% 4 groups: {genotype, treatment, color, line style}
groups = {
    'WT',   'sal', [0.20 0.44 0.84], '-' ;   % dark blue, solid
    'WT',   'lev', [0.55 0.75 0.95], '--';   % light blue, dashed
    'PS19', 'sal', [0.75 0.15 0.15], '-' ;   % dark red, solid
    'PS19', 'lev', [0.95 0.55 0.35], '--';   % orange, dashed
};

% Load both sheets
[t30, mm30, geno30, trt30, base30, nves30, mid30] = loadSheet(filename, sheet30, col_trace_start_30, stimOnsetSec_30, normalizeMode);
[t5,  mm5,  geno5,  trt5,  base5,  nves5,  mid5]  = loadSheet(filename, sheet5,  col_trace_start_5,  stimOnsetSec_5,  normalizeMode);

fprintf('Sheet 30-sec: %d mouse-treatment traces loaded.\n', size(mm30,1));
fprintf('Sheet 5-sec : %d mouse-treatment traces loaded.\n', size(mm5,1));

% Baseline control check 
figure('Position', [100 100 1200 450]);
subplot(1,2,1);
plotBaselinePanel(geno30, trt30, base30, groups, '30-sec sheet baselines');
subplot(1,2,2);
plotBaselinePanel(geno5,  trt5,  base5,  groups, '5-sec sheet baselines');

% Baseline mean +/- SE per group, then ANOVA and LME on each sheet's baseline
runBaselineANOVA(geno30, trt30, base30, mid30, '30-sec sheet');
runBaselineANOVA(geno5,  trt5,  base5,  mid5,  '5-sec sheet');

% Time-trace plots
ylab = pickYLabel(normalizeMode);
plotTraces(t30, mm30, geno30, trt30, nves30, groups, sprintf('30-sec stim: vessel diameter (%s)', normalizeMode), 30, ylab);
plotTraces(t5,  mm5,  geno5,  trt5,  nves5,  groups, sprintf('5-sec stim: vessel diameter (%s)',  normalizeMode),  5, ylab);

outDir = fileparts(which(filename));
if isempty(outDir), outDir = pwd; end

exportTraces(t30, mm30, geno30, trt30, mid30, '30sec', normalizeMode, outDir);
exportTraces(t5,  mm5,  geno5,  trt5,  mid5,  '5sec',  normalizeMode, outDir);

% Post-stim window stats
% 30-sec sheet: AUC only
plotWindow(t30, mm30, geno30, trt30, mid30, groups, winStart_30, winEnd_30, ylab, '30-sec stim', 'AUC');
runStats(t30, mm30, geno30, trt30, mid30, winStart_30, winEnd_30, '30-sec stim', 'AUC');

% 5-sec sheet: max + AUC
plotWindow(t5,  mm5,  geno5,  trt5,  mid5,  groups, winStart_5,  winEnd_5,  ylab, '5-sec stim',  'max');
runStats(t5,  mm5,  geno5,  trt5,  mid5,  winStart_5,  winEnd_5,  '5-sec stim',  'max');
plotWindow(t5,  mm5,  geno5,  trt5,  mid5,  groups, winStart_5,  winEnd_5,  ylab, '5-sec stim',  'AUC');
runStats(t5,  mm5,  geno5,  trt5,  mid5,  winStart_5,  winEnd_5,  '5-sec stim',  'AUC');

% Export to Excel (Prism-friendly boxplot format)
exportFile = 'VesselDiameter_metrics_for_Prism.xlsx';

% Compute per-row metrics for both sheets
auc30 = perRowMetric(mm30, t30, winStart_30, winEnd_30, 'AUC');
max5  = perRowMetric(mm5,  t5,  winStart_5,  winEnd_5,  'max');
auc5  = perRowMetric(mm5,  t5,  winStart_5,  winEnd_5,  'AUC');

% Write one sheet per metric: 4 columns (WT-sal, WT-lev, PS19-sal, PS19-lev)
writeGroupedSheet(exportFile, '30sec_baseline',  base30, geno30, trt30, mid30);
writeGroupedSheet(exportFile, '30sec_AUC',       auc30,  geno30, trt30, mid30);
writeGroupedSheet(exportFile, '5sec_baseline',   base5,  geno5,  trt5,  mid5);
writeGroupedSheet(exportFile, '5sec_max',        max5,   geno5,  trt5,  mid5);
writeGroupedSheet(exportFile, '5sec_AUC',        auc5,   geno5,  trt5,  mid5);

% Also write a long-format sheet with everything for reference
Lall = table();
Lall = [Lall; longTable(base30, geno30, trt30, mid30, '30sec', 'baseline_um')];
Lall = [Lall; longTable(auc30,  geno30, trt30, mid30, '30sec', 'AUC')];
Lall = [Lall; longTable(base5,  geno5,  trt5,  mid5,  '5sec',  'baseline_um')];
Lall = [Lall; longTable(max5,   geno5,  trt5,  mid5,  '5sec',  'max')];
Lall = [Lall; longTable(auc5,   geno5,  trt5,  mid5,  '5sec',  'AUC')];
writetable(Lall, exportFile, 'Sheet', 'long_format');

fprintf('\nExported to %s\n', exportFile);
fprintf('  Per-metric sheets (Prism-ready 4-column format): 30sec_baseline, 30sec_AUC, 5sec_baseline, 5sec_max, 5sec_AUC\n');
fprintf('  long_format sheet: all data in long format (for reference / other analyses)\n');

disp('Done.');

%% ================================================================
function [t, mouse_mean, mouse_geno, mouse_trt, baseline_mouse, n_vessels, mouse_id] = loadSheet(filename, sheet, colStart, stimOnset, normalizeMode)
    C = readcell(filename, 'Sheet', sheet);
    headers = string(C(1,:));
    data    = C(2:end,:);

    % Trim whitespace and normalize missing cells before matching
    headers_clean = strtrim(headers);
    headers_clean(ismissing(headers_clean)) = "";

    col_mouse = find(strcmpi(headers_clean, 'mouseID'));
    col_geno  = find(strcmpi(headers_clean, 'genotype'));
    col_trt   = find(strcmpi(headers_clean, 'treatment'));
    col_base  = find(strcmpi(headers_clean, 'baseline'));

    if isempty(col_mouse) || isempty(col_geno) || isempty(col_trt) || isempty(col_base)
        missing_cols = {};
        if isempty(col_mouse), missing_cols{end+1} = 'mouseID';  end
        if isempty(col_geno),  missing_cols{end+1} = 'genotype'; end
        if isempty(col_trt),   missing_cols{end+1} = 'treatment';end
        if isempty(col_base),  missing_cols{end+1} = 'baseline'; end
        printable = headers_clean(headers_clean ~= "");
        error(['Sheet %s: missing columns [%s].\nHeaders found (non-empty): %s\n' ...
               'Check spelling / case / whitespace in your header row.'], ...
              mat2str(sheet), strjoin(missing_cols, ', '), ...
              strjoin(cellstr(printable), ' | '));
    end

    mouseID   = string(data(:, col_mouse));
    genotype  = string(data(:, col_geno));
    treatment = lower(string(data(:, col_trt)));                % normalize case
    baseline  = cellfun(@(x) str2double(string(x)), data(:, col_base));

    % Time-series matrix and its time vector (from header row)
    trace_mat = cellfun(@(x) str2double(string(x)), data(:, colStart:end));
    t = str2double(string(C(1, colStart:end)));                 % header time values (s)
    t = t - stimOnset;                                          % re-zero at stim onset

    % Normalize each trial to its own baseline (if requested)
    if strcmpi(normalizeMode, 'pct')
        trace_mat = 100 .* (trace_mat - baseline) ./ baseline;   % % change
    end

    % Average per (mouse, treatment)
    key = mouseID + "_" + treatment;
    [ukeys, ~, ki] = unique(key);
    nU = numel(ukeys);

    mouse_mean     = nan(nU, numel(t));
    mouse_geno     = strings(nU,1);
    mouse_trt      = strings(nU,1);
    mouse_id       = strings(nU,1);
    baseline_mouse = nan(nU,1);
    n_vessels      = zeros(nU,1);

    for i = 1:nU
        mask            = (ki == i);
        mouse_mean(i,:) = mean(trace_mat(mask,:), 1, 'omitnan');
        idx             = find(mask, 1);
        mouse_id(i)     = mouseID(idx);
        mouse_geno(i)   = genotype(idx);
        mouse_trt(i)    = treatment(idx);
        baseline_mouse(i) = mean(baseline(mask), 'omitnan');
        n_vessels(i)    = nnz(mask);      % rows (vessel-trials) for this mouse-treatment
    end
end

function plotBaselinePanel(geno, trt, base, groups, ttl)
    nGroups = size(groups,1);
    hold on; box on; grid on;

    % Build categorical group labels in fixed order
    order = strings(nGroups,1);
    for g = 1:nGroups
        order(g) = sprintf('%s-%s', groups{g,1}, groups{g,2});
    end
    gname = strings(numel(geno),1);
    for i = 1:numel(geno)
        gname(i) = sprintf('%s-%s', geno(i), trt(i));
    end
    gCat = categorical(gname, order);

    boxchart(gCat, base, 'MarkerStyle','none', 'BoxFaceColor',[0.4 0.4 0.4]);

    % Overlay individual points and group mean marker
    for g = 1:nGroups
        mask = strcmpi(geno, groups{g,1}) & strcmpi(trt, groups{g,2});
        if ~any(mask), continue; end
        xj = g + (rand(nnz(mask),1)-0.5)*0.15;
        plot(xj, base(mask), 'o', 'Color', groups{g,3}, ...
            'MarkerFaceColor', groups{g,3}, 'MarkerSize', 6, ...
            'HandleVisibility','off');
        plot(g, mean(base(mask),'omitnan'), 'd', 'Color','k', ...
            'MarkerFaceColor','y', 'MarkerSize', 9, 'LineWidth', 1);
    end
    ylabel('Baseline diameter (\mum)');
    title(ttl);
end

function runBaselineANOVA(geno, trt, base, mid, tag)
    % Baseline diameter: mean +/- SE (um) per group
    fprintf('\n== Baseline diameter (%s): mean +/- SEM (um) ==\n', tag);
    for gg = ["WT","PS19"]
        for tt = ["sal","lev"]
            v = base(strcmpi(geno, gg) & strcmpi(trt, tt));
            v = v(~isnan(v));
            fprintf('  %-4s %-3s: %.2f +/- %.2f um (n = %d mice)\n', gg, tt, ...
                mean(v), std(v)/sqrt(numel(v)), numel(v));
        end
        % per genotype, both treatments pooled (each mouse averaged over its sessions first)
        gm = strcmpi(geno, gg);
        ids = unique(mid(gm));
        mv = arrayfun(@(id) mean(base(gm & mid == id), 'omitnan'), ids);
        fprintf('  %-4s all: %.2f +/- %.2f um (n = %d mice, averaged per mouse)\n', gg, ...
            mean(mv), std(mv)/sqrt(numel(mv)), numel(mv));
    end

    % LME mouse random effect, Satterthwaite df 
    try
        tblB = table(categorical(geno, {'WT','PS19'}), categorical(trt, {'sal','lev'}), ...
            categorical(mid), base, 'VariableNames', {'genotype','treatment','mouse','y'});
        lmeB = fitlme(tblB, 'y ~ genotype * treatment + (1|mouse)', 'FitMethod','REML');
        fprintf('\n== Baseline diameter LME (%s): y ~ genotype * treatment + (1|mouse) ==\n', tag);
        disp(anova(lmeB, 'DFMethod', 'satterthwaite'));
    catch ME
        warning('Baseline LME (%s) failed: %s', tag, ME.message);
    end

    try
        [~, tblA] = anovan(base, {cellstr(geno), cellstr(trt)}, ...
            'model', 'interaction', ...
            'varnames', {'genotype','treatment'}, ...
            'display', 'off');
        fprintf('\n== Baseline diameter 2-way ANOVA (%s) ==\n', tag);
        disp(cell2table(tblA(2:end,:), 'VariableNames', matlab.lang.makeValidName(tblA(1,:))));
    catch ME
        warning('Baseline ANOVA (%s) failed: %s', tag, ME.message);
    end
end

function ylab = pickYLabel(normalizeMode)
    switch lower(normalizeMode)
        case 'pct',   ylab = '\Delta Diameter (% from baseline)';
        case 'raw',   ylab = 'Vessel diameter (\mum)';
        otherwise,    ylab = 'Vessel diameter';
    end
end

function plotTraces(t, mouse_mean, mouse_geno, mouse_trt, n_vessels, groups, ttl, stimDur, ylab)
    nGroups = size(groups,1);
    figure('Position', [200 200 1100 500]); hold on; box on; grid on;

    hLines = gobjects(nGroups,1);
    labels = strings(nGroups,1);

    for g = 1:nGroups
        geno = groups{g,1};
        trt  = groups{g,2};
        col  = groups{g,3};
        lsty = groups{g,4};

        mask = strcmpi(mouse_geno, geno) & strcmpi(mouse_trt, trt);
        M    = mouse_mean(mask, :);

        mu = mean(M, 1, 'omitnan');
        n  = sum(~isnan(M), 1);
        se = std(M, 0, 1, 'omitnan') ./ sqrt(max(n,1));
        se(n < 2) = NaN;

        v = ~isnan(mu) & ~isnan(se);
        if any(v)
            fill([t(v) fliplr(t(v))], [mu(v)+se(v) fliplr(mu(v)-se(v))], ...
                 col, 'FaceAlpha', 0.20, 'EdgeColor', 'none', ...
                 'HandleVisibility','off');
        end

        hLines(g) = plot(t, mu, 'Color', col, 'LineWidth', 2, 'LineStyle', lsty);
        labels(g) = sprintf('%s-%s (n=%d mice, %d vessels)', geno, trt, nnz(mask), sum(n_vessels(mask)));
    end

    xline(0,       '--k', 'Stim ON',  'HandleVisibility','off');
    xline(stimDur, '--k', 'Stim OFF', 'HandleVisibility','off');
    if strcmp(get(gca,'YScale'),'linear'), yline(0,':k','HandleVisibility','off'); end
    xlabel('Time (s)');
    ylabel(ylab);
    title(ttl);
    legend(hLines, labels, 'Location','best'); legend boxoff;
end

function plotWindow(t, mouse_mean, mouse_geno, mouse_trt, mouse_id, groups, winStart, winEnd, ylab, tag, metric)
    if nargin < 11, metric = 'mean'; end
    nGroups = size(groups,1);
    win     = t >= winStart & t <= winEnd;

    groupLabels = strings(0,1);
    winValues   = [];
    for g = 1:nGroups
        geno = groups{g,1};
        trt  = groups{g,2};
        mask = strcmpi(mouse_geno, geno) & strcmpi(mouse_trt, trt);
        vals = computeMetric(mouse_mean, mask, t, win, metric);
        winValues   = [winValues; vals];
        groupLabels = [groupLabels; ...
            repmat(string(sprintf('%s-%s', geno, trt)), numel(vals), 1)];
    end

    order = strings(nGroups,1);
    for g = 1:nGroups
        order(g) = sprintf('%s-%s', groups{g,1}, groups{g,2});
    end

    figure('Position',[400 200 750 550]); hold on; box on; grid on;
    boxchart(categorical(groupLabels, order), winValues, ...
        'MarkerStyle','none', 'BoxFaceColor',[0.4 0.4 0.4]);

    % Overlay individual mouse points
    for g = 1:nGroups
        geno = groups{g,1};
        trt  = groups{g,2};
        mask = strcmpi(mouse_geno, geno) & strcmpi(mouse_trt, trt);
        vals = computeMetric(mouse_mean, mask, t, win, metric);
        xj = g + (rand(numel(vals),1)-0.5)*0.15;
        plot(xj, vals, 'o', 'Color', groups{g,3}, ...
            'MarkerFaceColor', groups{g,3}, 'MarkerSize', 6);
    end

    ylabel(sprintf('%s  %s (%g-%g s)', ylab, metric, winStart, winEnd));
    title(sprintf('%s [%s]: group comparison, %g-%g s window', tag, metric, winStart, winEnd));

    % Sig annotations: 4 brackets
    %   Paired  : WT sal vs WT lev, PS19 sal vs PS19 lev
    %   Unpaired: WT-sal vs PS19-sal, WT-lev vs PS19-lev
    annotateAllSig(mouse_mean, mouse_geno, mouse_trt, mouse_id, t, win, metric);
end

function vals = computeMetric(mouse_mean, mask, t, win, metric)
% Compute scalar metric per row of mouse_mean 
    rows = find(mask);
    vals = nan(numel(rows), 1);
    for kk = 1:numel(rows)
        trace = mouse_mean(rows(kk), win);
        if all(isnan(trace)), continue; end
        switch lower(metric)
            case 'mean'
                vals(kk) = mean(trace, 'omitnan');
            case 'max'
                vals(kk) = max(trace, [], 'omitnan');
            case 'auc'
                tt = t(win);
                v  = ~isnan(trace);
                if nnz(v) >= 2
                    vals(kk) = trapz(tt(v), trace(v));
                end
            otherwise
                error('Unknown metric: %s', metric);
        end
    end
end

function annotateAllSig(mouse_mean, mouse_geno, mouse_trt, mouse_id, t, win, metric)
% Add 4 sig brackets:
%   Paired  : WT sal vs WT lev (boxes 1-2), PS19 sal vs PS19 lev (boxes 3-4)
%   Unpaired: WT-sal vs PS19-sal (1-3), WT-lev vs PS19-lev (2-4)
    yTop = max(ylim);
    dy   = 0.05 * (yTop - min(ylim));

    % Paired sal vs lev per genotype (bottom brackets)
    genos   = {'WT','PS19'};
    pairIdx = {[1 2], [3 4]};
    for k = 1:numel(genos)
        [sal, lev, ok] = pairByMouse(mouse_mean, mouse_geno, mouse_trt, mouse_id, genos{k}, t, win, metric);
        if ~ok, continue; end
        p = signrank(sal, lev);
        star = pToStars(p);
        x = pairIdx{k};
        y = yTop + dy;
        plot(x, [y y], 'k-', 'LineWidth', 1.2);
        plot([x(1) x(1)], [y-dy*0.3 y], 'k-', 'LineWidth', 1.2);
        plot([x(2) x(2)], [y-dy*0.3 y], 'k-', 'LineWidth', 1.2);
        text(mean(x), y + dy*0.15, sprintf('%s p=%.3g', star, p), ...
            'HorizontalAlignment','center','FontSize',9);
        yTop = y + dy;
    end

    % Unpaired WT vs PS19 per treatment (top brackets)
    trtNames = {'sal','lev'};
    trtPairs = {[1 3], [2 4]};
    for k = 1:numel(trtNames)
        trt = trtNames{k};
        wtRows = strcmpi(mouse_geno,'WT')   & strcmpi(mouse_trt, trt);
        psRows = strcmpi(mouse_geno,'PS19') & strcmpi(mouse_trt, trt);
        wtVals = computeMetric(mouse_mean, wtRows, t, win, metric);
        psVals = computeMetric(mouse_mean, psRows, t, win, metric);
        wtVals = wtVals(~isnan(wtVals));
        psVals = psVals(~isnan(psVals));
        if numel(wtVals) < 2 || numel(psVals) < 2, continue; end
        p = ranksum(wtVals, psVals);
        star = pToStars(p);
        x = trtPairs{k};
        y = yTop + dy*0.8;
        plot(x, [y y], 'k-', 'LineWidth', 1.4);
        plot([x(1) x(1)], [y-dy*0.3 y], 'k-', 'LineWidth', 1.4);
        plot([x(2) x(2)], [y-dy*0.3 y], 'k-', 'LineWidth', 1.4);
        text(mean(x), y + dy*0.15, ...
            sprintf('WT-%s vs PS19-%s %s p=%.3g', trt, trt, star, p), ...
            'HorizontalAlignment','center','FontSize',9);
        yTop = y + dy*0.9;
    end
    ylim([min(ylim), yTop + dy]);
end

function [sal, lev, ok] = pairByMouse(mouse_mean, mouse_geno, mouse_trt, mouse_id, geno, t, win, metric)
    if nargin < 8, metric = 'mean'; end
    gmask = strcmpi(mouse_geno, geno);
    ids   = unique(mouse_id(gmask));
    sal = []; lev = [];
    for i = 1:numel(ids)
        s = strcmpi(mouse_id, ids(i)) & gmask & strcmpi(mouse_trt, 'sal');
        l = strcmpi(mouse_id, ids(i)) & gmask & strcmpi(mouse_trt, 'lev');
        if any(s) && any(l)
            sVal = computeMetric(mouse_mean, s, t, win, metric);
            lVal = computeMetric(mouse_mean, l, t, win, metric);
            if ~isnan(sVal) && ~isnan(lVal)
                sal(end+1,1) = sVal;
                lev(end+1,1) = lVal;
            end
        end
    end
    ok = numel(sal) >= 2;
end

function s = pToStars(p)
    if     p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = 'n.s.';
    end
end

function vals = perRowMetric(mouse_mean, t, winStart, winEnd, metric)
    win = t >= winStart & t <= winEnd;
    n = size(mouse_mean, 1);
    vals = nan(n, 1);
    for i = 1:n
        m = false(n,1); m(i) = true;
        vals(i) = computeMetric(mouse_mean, m, t, win, metric);
    end
end

function writeGroupedSheet(fname, sheetName, vals, geno, trt, mid)
    % Prism: one column per group (WT-sal, WT-lev, PS19-sal, PS19-lev)
    genos = {'WT','PS19'};
    trts  = {'sal','lev'};
    cols = struct();
    ids  = struct();
    maxLen = 0;
    colNames = {};
    for gg = 1:2
        for tt = 1:2
            key = sprintf('%s_%s', genos{gg}, trts{tt});
            mask = strcmpi(geno, genos{gg}) & strcmpi(trt, trts{tt});
            v = vals(mask);
            m = mid(mask);
            cols.(key) = v;
            ids.(key)  = m;
            maxLen = max(maxLen, numel(v));
            colNames{end+1} = key;
        end
    end
    % Pad with NaN to equal length
    T = table();
    for k = 1:numel(colNames)
        v = cols.(colNames{k});
        v = [v; nan(maxLen - numel(v), 1)]; 
        T.(colNames{k}) = v;
    end
    writetable(T, fname, 'Sheet', sheetName);
end

function T = longTable(vals, geno, trt, mid, sheetTag, metricName)
    n = numel(vals);
    T = table( ...
        repmat(string(sheetTag),  n, 1), ...
        repmat(string(metricName),n, 1), ...
        string(mid(:)), ...
        string(geno(:)), ...
        string(trt(:)),  ...
        vals(:), ...
        'VariableNames', {'sheet','metric','mouse','genotype','treatment','value'});
end

function runStats(t, mouse_mean, mouse_geno, mouse_trt, mouse_id, winStart, winEnd, tag, metric)
    if nargin < 9, metric = 'mean'; end
    win = t >= winStart & t <= winEnd;
    % Per-row metric (one value per mouse-treatment)
    winMetric = nan(size(mouse_mean,1), 1);
    for i = 1:size(mouse_mean,1)
        winMetric(i) = computeMetric(mouse_mean, false(size(mouse_mean,1),1) | (1:size(mouse_mean,1))'==i, t, win, metric);
    end

    % Descriptive summary 
    fprintf('\n-- %s [%s]: descriptive summary of window %s (%g-%g s) --\n', tag, metric, metric, winStart, winEnd);
    genos = {'WT','PS19'}; trts = {'sal','lev'};
    descTbl = table('Size',[0 5], ...
        'VariableTypes',{'string','string','double','double','double'}, ...
        'VariableNames',{'Genotype','Treatment','n_mice','mean','sd'});
    for gg = 1:2, for tt = 1:2
        mask = strcmpi(mouse_geno, genos{gg}) & strcmpi(mouse_trt, trts{tt});
        vals = winMetric(mask);
        descTbl = [descTbl; {genos{gg}, trts{tt}, nnz(mask), mean(vals,'omitnan'), std(vals,'omitnan')}]; 
    end, end
    disp(descTbl);

    % Primary: LME (genotype x treatment with mouse random effect) 
    tbl = table( ...
        categorical(mouse_geno, {'WT','PS19'}), ...
        categorical(mouse_trt,  {'sal','lev'}), ...
        categorical(mouse_id), ...
        winMetric, ...
        'VariableNames', {'genotype','treatment','mouse','y'});
    try
        lme = fitlme(tbl, 'y ~ genotype * treatment + (1|mouse)', 'FitMethod','REML');
        fprintf('\n-- %s [%s]: LME  y ~ genotype * treatment + (1|mouse), Satterthwaite df --\n', tag, metric);
        disp(anova(lme, 'DFMethod', 'satterthwaite'));   % small-sample df (few mice)
    catch ME
        warning('%s: LME failed (%s). Falling back to 2-way ANOVA.', tag, ME.message);
        [~, atbl] = anovan(winMetric, {cellstr(mouse_geno), cellstr(mouse_trt)}, ...
            'model','interaction','varnames',{'genotype','treatment'}, 'display','off');
        fprintf('\n-- %s [%s]: 2-way ANOVA on window %s --\n', tag, metric, metric);
        disp(cell2table(atbl(2:end,:), 'VariableNames', matlab.lang.makeValidName(atbl(1,:))));
    end

    % Paired Wilcoxon: sal vs lev within each genotype
    fprintf('\n-- %s [%s]: paired Wilcoxon (Sal vs Lev) per genotype --\n', tag, metric);
    for gname = ["WT","PS19"]
        [sal, lev, ok] = pairByMouse(mouse_mean, mouse_geno, mouse_trt, mouse_id, gname, t, win, metric);
        if ok
            p = signrank(sal, lev);
            fprintf('  %s: n=%d paired mice, median(Sal)=%.4g, median(Lev)=%.4g, p=%.4f (%s)\n', ...
                gname, numel(sal), median(sal), median(lev), p, pToStars(p));
        else
            fprintf('  %s: not enough paired mice (n=%d).\n', gname, numel(sal));
        end
    end

    % Unpaired WT vs PS19 within each treatment 
    fprintf('\n-- %s [%s]: WT vs PS19 per treatment (unpaired rank-sum) --\n', tag, metric);
    for trt = ["sal","lev"]
        wtV = winMetric(strcmpi(mouse_geno,'WT')   & strcmpi(mouse_trt, trt));
        psV = winMetric(strcmpi(mouse_geno,'PS19') & strcmpi(mouse_trt, trt));
        wtV = wtV(~isnan(wtV));
        psV = psV(~isnan(psV));
        if numel(wtV) >= 2 && numel(psV) >= 2
            p = ranksum(wtV, psV);
            fprintf('  %s:  n_WT=%d median=%.4g,  n_PS19=%d median=%.4g,  p=%.4f (%s)\n', ...
                trt, numel(wtV), median(wtV), numel(psV), median(psV), p, pToStars(p));
        else
            fprintf('  %s: not enough mice (n_WT=%d, n_PS19=%d).\n', trt, numel(wtV), numel(psV));
        end
    end

    % Between-genotype: rank-sum on (lev - sal) delta 
    fprintf('\n-- %s [%s]: WT vs PS19 comparison of (Lev - Sal) delta --\n', tag, metric);
    [salWT,levWT,okWT] = pairByMouse(mouse_mean, mouse_geno, mouse_trt, mouse_id, 'WT',   t, win, metric);
    [salPS,levPS,okPS] = pairByMouse(mouse_mean, mouse_geno, mouse_trt, mouse_id, 'PS19', t, win, metric);
    if okWT && okPS
        dWT = levWT - salWT; dPS = levPS - salPS;
        p = ranksum(dWT, dPS);
        fprintf('  WT (n=%d) delta median=%.4g, PS19 (n=%d) delta median=%.4g, p=%.4f (%s)\n', ...
            numel(dWT), median(dWT), numel(dPS), median(dPS), p, pToStars(p));
    else
        fprintf('  Not enough paired mice for between-genotype delta comparison.\n');
    end
end

function exportTraces(t, mouse_mean, mouse_geno, mouse_trt, mouse_id, tag, normalizeMode, outDir)
% One CSV per stimulation protocol: time in column 1, then one column per
% mouse x treatment. The mean and SE drawn in the figure are the mean and
% SE across the columns of each group.

    groups = {'WT','sal'; 'WT','lev'; 'PS19','sal'; 'PS19','lev'};

    T = table(t(:), 'VariableNames', {'time_s'});
    for g = 1:size(groups,1)
        mask = strcmpi(mouse_geno, groups{g,1}) & strcmpi(mouse_trt, groups{g,2});
        rows = find(mask);
        for k = 1:numel(rows)
            col = matlab.lang.makeValidName(sprintf('%s_%s_%s', ...
                  groups{g,1}, groups{g,2}, mouse_id(rows(k))));
            T.(col) = mouse_mean(rows(k), :)';
        end
    end

    fn = fullfile(outDir, sprintf('SourceData_VesselDiameter_%s_%s_perMouse.csv', ...
                  tag, lower(normalizeMode)));
    writetable(T, fn);
    fprintf('%s : %d time points, %d mouse-treatment traces\n', fn, height(T), width(T)-1);
end