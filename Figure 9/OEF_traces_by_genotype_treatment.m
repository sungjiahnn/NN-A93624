%% ===== OEF trace analysis: WT/PS19 x Sal/Lev =====
% Sung Ji Ahn
%
% Single Excel file with all traces. Expected header columns:
%   mouseID (or mouse), genotype (WT/PS19), treatment (sal/lev),
%   av (values 'a' for arteriole, 'v' for venule),
%   ...then pO2 time-series columns with time (in seconds) as headers.
%
% For each (mouse, treatment):
%   pO2_a = mean of all 'a' rows for that mouse-treatment
%   pO2_v = mean of all 'v' rows
%   sa    = Hill(pO2_a),  sv = Hill(pO2_v)     (n = 2.59, K = 40.2 mmHg)
%   OEF   = (sa - sv) / sa
%
% Plots for the 4 groups (WT-sal, WT-lev, PS19-sal, PS19-lev):
%   Fig 1: mean +/- SEM OEF trace over time
%   Fig 2: mean +/- SEM sO2 traces (arteriole and venule as subplots)
%
% Statistics (epoch metrics, Figs 5-9):
%   LME per metric: y ~ genotype * treatment + (1|mouse), Satterthwaite df.
%   Brackets: LME contrasts between the 4 groups, Holm-corrected across all 6
%   pairwise comparisons (only the 4 relevant ones are drawn). The genotype,
%   treatment and interaction P values are printed in the top-left of each plot.
% Paired delta (Lev - Sal per mouse, Figs 9b): WT vs PS19, Mann-Whitney U test.
% All P values are also saved to OEF_stats_summary.csv.

clear; clc; close all;

%% SETTINGS
filename        = 'OxygenIVLevtreatmentWS1.xlsx';  
sheetIdx        = 1;
col_trace_start = 9;                 % first pO2 column (edit after checking file)
                                     %  (4 metadata cols: mouseID/genotype/treatment/av -> trace at col 5)
stimOnsetSec    = 15;                % t = 0 is stim onset; subtracted from header times
stimDur         = 30;                % stim duration (s), used for Stim ON/OFF markers

% Hill equation constants for pO2 -> sO2 (adult mouse Hb)
hill_n = 2.59;
hill_K = 40.2;   % P50 in mmHg

% Windows for epoch-based extraction (in seconds, t=0 = stim onset)
baselineWin = [-10 0];      % pre-stim baseline
stimWin     = [0 33];      % during stim (peak / AUC extracted here)
recoveryWin = [35 40];     % post-stim recovery

% 4 groups: {genotype, treatment, color, line style}
groups = {
    'WT',   'sal', [0.20 0.44 0.84], '-' ;   % dark blue, solid
    'WT',   'lev', [0.55 0.75 0.95], '--';   % light blue, dashed
    'PS19', 'sal', [0.75 0.15 0.15], '-' ;   % dark red, solid
    'PS19', 'lev', [0.95 0.55 0.35], '--';   % orange, dashed
};

% Load
C       = readcell(filename, 'Sheet', sheetIdx);
headers = strtrim(string(C(1,:)));
headers(ismissing(headers)) = "";
data    = C(2:end,:);

col_mouse = find(strcmpi(headers,'mouseID') | strcmpi(headers,'mouse'), 1);
col_geno  = find(strcmpi(headers,'genotype'),  1);
col_trt   = find(strcmpi(headers,'treatment'), 1);
col_av    = find(strcmpi(headers,'av'),        1);

if isempty(col_mouse) || isempty(col_geno) || isempty(col_trt) || isempty(col_av)
    error('Missing one of the required columns (mouseID, genotype, treatment, av). Found: %s', ...
        strjoin(cellstr(headers(headers ~= "")), ' | '));
end

mouseID   = string(data(:, col_mouse));
genotype  = string(data(:, col_geno));
treatment = lower(string(data(:, col_trt)));
av        = lower(string(data(:, col_av)));

pO2_mat = cellfun(@(x) str2double(string(x)), data(:, col_trace_start:end));
t = str2double(string(C(1, col_trace_start:end)));  % time from header row
t = t - stimOnsetSec;                                % re-zero at stim onset

fprintf('Loaded %d rows, %d timepoints.\n', size(pO2_mat,1), size(pO2_mat,2));

% Per (mouse, treatment): compute sa, sv, OEF
key = mouseID + "_" + treatment;
[ukeys, ~, ki] = unique(key);
nU = numel(ukeys);

sa_mat   = nan(nU, numel(t));
sv_mat   = nan(nU, numel(t));
oef_mat  = nan(nU, numel(t));
pO2a_mat = nan(nU, numel(t));   % arteriole pO2 per (mouse, treatment)
pO2v_mat = nan(nU, numel(t));   % venule pO2 per (mouse, treatment)
mouse_geno = strings(nU,1);
mouse_trt  = strings(nU,1);
mouse_id   = strings(nU,1);

for i = 1:nU
    mask = (ki == i);
    aMask = mask & (av == "a");
    vMask = mask & (av == "v");

    idx = find(mask, 1);
    mouse_id(i)   = mouseID(idx);
    mouse_geno(i) = genotype(idx);
    mouse_trt(i)  = treatment(idx);

    if any(aMask)
        pO2_a = mean(pO2_mat(aMask, :), 1, 'omitnan');
        pO2a_mat(i,:) = pO2_a;
        sa_mat(i,:)   = hillSat(pO2_a, hill_n, hill_K);
    end
    if any(vMask)
        pO2_v = mean(pO2_mat(vMask, :), 1, 'omitnan');
        pO2v_mat(i,:) = pO2_v;
        sv_mat(i,:)   = hillSat(pO2_v, hill_n, hill_K);
    end
    if any(aMask) && any(vMask)
        oef_mat(i,:) = (sa_mat(i,:) - sv_mat(i,:)) ./ sa_mat(i,:);
    end
end

fprintf('%d unique (mouse, treatment) combinations.\n', nU);

% Diagnostic: per group, how many mouse-treatments have valid a / v / OEF?
fprintf('\n-- Per-group diagnostics --\n');
for g = 1:size(groups,1)
    geno = groups{g,1}; trt = groups{g,2};
    mask = strcmpi(mouse_geno, geno) & strcmpi(mouse_trt, trt);
    hasA = mask & any(~isnan(sa_mat), 2);
    hasV = mask & any(~isnan(sv_mat), 2);
    hasO = mask & any(~isnan(oef_mat), 2);
    fprintf('  %s-%s: %d mice-trt, valid a=%d, v=%d, OEF (both a&v)=%d\n', ...
        geno, trt, nnz(mask), nnz(hasA), nnz(hasV), nnz(hasO));
end

% Fig 1: OEF traces (4 groups)
plotTraces(t, oef_mat, mouse_geno, mouse_trt, groups, ...
    'OEF: Genotype x Treatment', stimDur, 'OEF (a.u.)');

% Fig 2: sO2 traces (arteriole + venule subplots)
%{
figure('Position',[100 600 1400 500]);

subplot(1,2,1);
plotTracesAx(gca, t, sa_mat, mouse_geno, mouse_trt, groups, ...
    'Arteriole sO_2', stimDur, 'sO_2');

subplot(1,2,2);
plotTracesAx(gca, t, sv_mat, mouse_geno, mouse_trt, groups, ...
    'Venule sO_2', stimDur, 'sO_2');
%}
% Fig 3: pO2 traces (arteriole + venule subplots)
figure('Position',[100 100 1400 500]);

subplot(1,2,1);
plotTracesAx(gca, t, pO2a_mat, mouse_geno, mouse_trt, groups, ...
    'Arteriole pO_2', stimDur, 'pO_2 (mmHg)');

subplot(1,2,2);
plotTracesAx(gca, t, pO2v_mat, mouse_geno, mouse_trt, groups, ...
    'Venule pO_2', stimDur, 'pO_2 (mmHg)');

% Fig 4: Paired-normalized OEF (Lev - Sal per mouse)
% For each mouse with BOTH sal and lev, compute deltaOEF(t) = OEF_lev(t) - OEF_sal(t).
% Plot mean +/- SEM by genotype (2 groups: WT, PS19).
uMice = unique(mouse_id);
deltaOEF = nan(numel(uMice), numel(t));
delta_geno = strings(numel(uMice), 1);
for i = 1:numel(uMice)
    mid = uMice(i);
    salIdx = find(mouse_id == mid & mouse_trt == "sal", 1);
    levIdx = find(mouse_id == mid & mouse_trt == "lev", 1);
    if isempty(salIdx) || isempty(levIdx), continue; end
    salO = oef_mat(salIdx, :);
    levO = oef_mat(levIdx, :);
    if all(isnan(salO)) || all(isnan(levO)), continue; end
    deltaOEF(i, :) = levO - salO;
    delta_geno(i)  = mouse_geno(salIdx);
end

fprintf('\n-- Paired OEF: mice with BOTH sal and lev per genotype --\n');
for gname = ["WT","PS19"]
    n_paired = nnz(delta_geno == gname & any(~isnan(deltaOEF),2));
    fprintf('  %s: %d mice with paired OEF\n', gname, n_paired);
end

% 2 groups (WT, PS19) — reuse plotTracesAx with a fake "treatment" column
groups2 = {
    'WT',   'delta', [0.20 0.44 0.84], '-';
    'PS19', 'delta', [0.75 0.15 0.15], '-';
};
delta_trt = repmat("delta", numel(uMice), 1);

figure('Position',[300 300 1200 500]);
plotTracesAx(gca, t, deltaOEF, delta_geno, delta_trt, groups2, ...
    'Paired-normalized OEF (Lev - Sal per mouse)', stimDur, '\Delta OEF (Lev - Sal)');
yline(0, ':k', 'HandleVisibility','off');

% Export per-mouse traces for Source Data 
outDir = fileparts(which(filename));
if isempty(outDir), outDir = pwd; end

exportTraceMatrix(t, pO2a_mat, mouse_geno, mouse_trt, mouse_id, 'pO2_arteriole', outDir);
exportTraceMatrix(t, pO2v_mat, mouse_geno, mouse_trt, mouse_id, 'pO2_venule',    outDir);
exportTraceMatrix(t, oef_mat,  mouse_geno, mouse_trt, mouse_id, 'OEF',           outDir);
exportDeltaMatrix(t, deltaOEF, delta_geno, uMice,               'OEF_delta',     outDir);

% Epoch-based metrics per mouse-treatment
% baseline_OEF   : mean OEF during baselineWin (raw)
% stim_OEF       : mean OEF during stimWin (raw)
% stim_dOEF      : mean (OEF - baseline) during stimWin  (delta from own baseline)
% recovery_OEF   : mean OEF during recoveryWin (raw)
% recovery_dOEF  : mean (OEF - baseline) during recoveryWin (delta)
baseIdx = t >= baselineWin(1) & t <= baselineWin(2);
stimIdx = t >= stimWin(1)     & t <= stimWin(2);
recIdx  = t >= recoveryWin(1) & t <= recoveryWin(2);

nRows = size(oef_mat,1);
baseline_OEF   = nan(nRows,1);
stim_OEF       = nan(nRows,1);
stim_dOEF      = nan(nRows,1);
recovery_OEF   = nan(nRows,1);
recovery_dOEF  = nan(nRows,1);
for i = 1:nRows
    trace = oef_mat(i, :);
    if all(isnan(trace)), continue; end
    baseVal = mean(trace(baseIdx), 'omitnan');
    stimVal = mean(trace(stimIdx), 'omitnan');
    recVal  = mean(trace(recIdx),  'omitnan');
    baseline_OEF(i)  = baseVal;
    stim_OEF(i)      = stimVal;
    stim_dOEF(i)     = stimVal - baseVal;
    recovery_OEF(i)  = recVal;
    recovery_dOEF(i) = recVal - baseVal;
end

fprintf('\n-- Epoch metrics extracted for %d mouse-treatments --\n', nRows);

% Bonferroni correction across raw-OEF epoch plots:
% 3 epochs (baseline / stim / recovery) x 4 pairwise comparisons = 12 tests
bonfN_raw = 3 * 4;

statsAll = table();

% Fig 5: Baseline OEF (raw, per group)
statsAll = [statsAll; plotMetricBox(baseline_OEF, mouse_geno, mouse_trt, mouse_id, groups, ...
    sprintf('Baseline OEF (%g to %g s, pre-stim)', baselineWin(1), baselineWin(2)), ...
    'Baseline OEF', bonfN_raw)];

% Fig 6: Stim OEF (raw mean, per group)
statsAll = [statsAll; plotMetricBox(stim_OEF, mouse_geno, mouse_trt, mouse_id, groups, ...
    sprintf('Stim OEF (mean, %g-%g s)', stimWin(1), stimWin(2)), ...
    'Stim OEF (mean)', bonfN_raw)];

% Fig 7: Stim Δ OEF (stim minus baseline, per mouse)
statsAll = [statsAll; plotMetricBox(stim_dOEF, mouse_geno, mouse_trt, mouse_id, groups, ...
    sprintf('Stim \\Delta OEF (stim - baseline, %g-%g s)', stimWin(1), stimWin(2)), ...
    'Stim \Delta OEF')];

% Fig 8: Recovery OEF (raw mean)
statsAll = [statsAll; plotMetricBox(recovery_OEF, mouse_geno, mouse_trt, mouse_id, groups, ...
    sprintf('Recovery OEF (mean, %g-%g s)', recoveryWin(1), recoveryWin(2)), ...
    'Recovery OEF (mean)', bonfN_raw)];

% Fig 9: Recovery Δ OEF (recovery minus baseline, per mouse)
statsAll = [statsAll; plotMetricBox(recovery_dOEF, mouse_geno, mouse_trt, mouse_id, groups, ...
    sprintf('Recovery \\Delta OEF (recovery - baseline, %g-%g s)', recoveryWin(1), recoveryWin(2)), ...
    'Recovery \Delta OEF')];

% Nested LME across epochs
% Stack the three epoch means into long format so each mouse-treatment
% contributes 3 rows (baseline, stim, recovery). Then:
%   OEF ~ genotype * treatment * epoch + (1|mouse) + (1|mouse:treatment)
% where mouse:treatment (imaging session) is nested within mouse.
% This directly tests genotype x epoch and treatment x epoch interactions.

nMT = size(oef_mat, 1);
lme_geno = [mouse_geno;  mouse_geno;  mouse_geno];
lme_trt  = [mouse_trt;   mouse_trt;   mouse_trt];
lme_mid  = [mouse_id;    mouse_id;    mouse_id];
lme_epoch = [repmat("baseline",nMT,1); repmat("stim",nMT,1); repmat("recovery",nMT,1)];
lme_val   = [baseline_OEF; stim_OEF; recovery_OEF];
lme_session = lme_mid + "_" + lme_trt;     % mouse-treatment session ID

tbl_nested = table( ...
    categorical(lme_geno,  {'WT','PS19'}), ...
    categorical(lme_trt,   {'sal','lev'}), ...
    categorical(lme_epoch, {'baseline','stim','recovery'}), ...
    categorical(lme_mid), ...
    categorical(lme_session), ...
    lme_val, ...
    'VariableNames', {'genotype','treatment','epoch','mouse','session','OEF'});
tbl_nested = tbl_nested(~isnan(tbl_nested.OEF), :);

fprintf('\n===== NESTED LME (all epochs pooled) =====\n');
fprintf('Model: OEF ~ genotype * treatment * epoch + (1|mouse) + (1|mouse:session)\n');
fprintf('N observations: %d  (mouse-treatments x 3 epochs, minus NaN)\n', height(tbl_nested));

try
    lme_nested = fitlme(tbl_nested, ...
        'OEF ~ genotype * treatment * epoch + (1|mouse) + (1|session)', ...
        'FitMethod','REML');
    disp(lme_nested);
    fprintf('\n-- ANOVA table for nested LME (Satterthwaite df) --\n');
    disp(anova(lme_nested, 'DFMethod', 'satterthwaite'));
catch ME
    warning('Nested LME with session random effect failed (%s). Trying (1|mouse) only.', ME.message);
    lme_nested = fitlme(tbl_nested, ...
        'OEF ~ genotype * treatment * epoch + (1|mouse)', ...
        'FitMethod','REML');
    disp(lme_nested);
    fprintf('\n-- ANOVA table for nested LME (simpler random structure, Satterthwaite df) --\n');
    disp(anova(lme_nested, 'DFMethod', 'satterthwaite'));
end


% Fig 9b: Paired-normalized (Lev - Sal) OEF per epoch 
% Per mouse: mean of deltaOEF(t) = OEF_lev(t) - OEF_sal(t) within each epoch.
% Compare WT vs PS19 with Wilcoxon rank-sum. 
delta_baseline = nan(numel(uMice), 1);
delta_stim     = nan(numel(uMice), 1);
delta_recovery = nan(numel(uMice), 1);
for i = 1:numel(uMice)
    if all(isnan(deltaOEF(i,:))), continue; end
    delta_baseline(i) = mean(deltaOEF(i, baseIdx), 'omitnan');
    delta_stim(i)     = mean(deltaOEF(i, stimIdx), 'omitnan');
    delta_recovery(i) = mean(deltaOEF(i, recIdx),  'omitnan');
end

statsAll = [statsAll; plotDeltaMetricBox(delta_baseline, delta_geno, ...
    sprintf('\\Delta OEF (Lev - Sal), baseline window %g-%g s', baselineWin(1), baselineWin(2)), ...
    '\Delta OEF (Lev - Sal)')];
statsAll = [statsAll; plotDeltaMetricBox(delta_stim, delta_geno, ...
    sprintf('\\Delta OEF (Lev - Sal), stim window %g-%g s', stimWin(1), stimWin(2)), ...
    '\Delta OEF (Lev - Sal)')];
statsAll = [statsAll; plotDeltaMetricBox(delta_recovery, delta_geno, ...
    sprintf('\\Delta OEF (Lev - Sal), recovery window %g-%g s', recoveryWin(1), recoveryWin(2)), ...
    '\Delta OEF (Lev - Sal)')];

fprintf('\n===== Summary of all P values (also saved to OEF_stats_summary.csv) =====\n');
disp(statsAll);
writetable(statsAll, 'OEF_stats_summary.csv');

% Fig 10: Point-by-point WT vs PS19 delta with FDR 
% At each timepoint, rank-sum test on deltaOEF (WT vs PS19). Apply BH-FDR
% across all timepoints. Highlight timepoints where q < 0.05.
alphaFDR = 0.05;
nT = numel(t);
pvals = nan(1, nT);
for k = 1:nT
    wV = deltaOEF(delta_geno=="WT",   k);
    pV = deltaOEF(delta_geno=="PS19", k);
    wV = wV(~isnan(wV)); pV = pV(~isnan(pV));
    if numel(wV) >= 2 && numel(pV) >= 2
        pvals(k) = ranksum(wV, pV);
    end
end
qvals = bh_fdr(pvals);
sig   = qvals < alphaFDR;
fprintf('\n-- Point-by-point WT vs PS19 delta OEF: %d/%d timepoints significant at q<%g\n', ...
    nnz(sig), nnz(~isnan(qvals)), alphaFDR);

figure('Position',[350 100 1200 700]);

% Top panel: delta traces (WT vs PS19) with sig highlight
ax1 = subplot(2,1,1); hold on; box on; grid on;
plotTracesAx(ax1, t, deltaOEF, delta_geno, delta_trt, groups2, ...
    'Paired \Delta OEF (Lev - Sal) with WT vs PS19 significance (q<0.05, BH-FDR)', ...
    stimDur, '\Delta OEF');
yline(ax1, 0, ':k', 'HandleVisibility','off');
% Highlight significant timepoints as gold band at the bottom of the axes
yl = ylim(ax1);
sigY = yl(1) + 0.02*(yl(2)-yl(1));
plot(ax1, t(sig), sigY*ones(nnz(sig),1), 's', ...
    'MarkerFaceColor',[1 0.75 0], 'MarkerEdgeColor',[0.6 0.4 0], ...
    'MarkerSize',6, 'DisplayName', sprintf('q<%g',alphaFDR));

% Bottom panel: -log10(q) time trace with threshold
ax2 = subplot(2,1,2); hold on; box on; grid on;
neglogq = -log10(qvals);
plot(ax2, t, neglogq, 'k-', 'LineWidth', 1.5);
% Fill significant regions
sigBand = neglogq;
sigBand(~sig) = NaN;
plot(ax2, t, sigBand, 'r-', 'LineWidth', 3);
yline(ax2, -log10(alphaFDR), '--r', sprintf('q = %g', alphaFDR), 'LabelHorizontalAlignment','left');
xline(ax2, 0,       '--k','Stim ON', 'HandleVisibility','off');
xline(ax2, stimDur, '--k','Stim OFF','HandleVisibility','off');
xlabel(ax2, 'Time (s)');
ylabel(ax2, '-log_{10}(q)');
title(ax2, sprintf('BH-FDR corrected significance (WT vs PS19 \\Delta OEF): %d/%d timepoints', ...
    nnz(sig), nnz(~isnan(qvals))));

disp('Done.');

%% ================================================================
function s = hillSat(pO2, n, K)
    s = (pO2.^n) ./ (pO2.^n + K.^n);
end

function S = plotMetricBox(vals, mouse_geno, mouse_trt, mouse_id, groups, ttl, ylab, ~)
% Box + dots for one epoch metric, 4 groups (WT-sal, WT-lev, PS19-sal, PS19-lev).
% Stats: LME y ~ genotype * treatment + (1|mouse), Satterthwaite df.
%   - genotype / treatment / interaction P printed in the top-left of the plot
%   - brackets: LME contrasts, Holm-corrected across all 6 pairwise comparisons;
%     drawn: WT sal vs lev, PS19 sal vs lev, WT vs PS19 (sal), WT vs PS19 (lev)
% Returns a table of all P values for the summary csv.
    nGroups = size(groups,1);
    order = strings(nGroups,1);
    for g = 1:nGroups
        order(g) = sprintf('%s-%s', groups{g,1}, groups{g,2});
    end
    gname = mouse_geno + "-" + mouse_trt;
    gCat  = categorical(gname, order);

    figure('Position',[400 400 800 520]); hold on; box on; grid on;
    boxchart(gCat, vals, 'MarkerStyle','none', 'BoxFaceColor',[0.4 0.4 0.4]);
    for g = 1:nGroups
        mask = strcmpi(mouse_geno, groups{g,1}) & strcmpi(mouse_trt, groups{g,2});
        vv = vals(mask);
        xj = g + (rand(numel(vv),1)-0.5)*0.15;
        plot(xj, vv, 'o', 'Color', groups{g,3}, 'MarkerFaceColor', groups{g,3}, ...
            'MarkerSize', 6, 'HandleVisibility','off');
    end
    yline(0, ':k', 'HandleVisibility','off');
    ylabel(ylab); title(ttl);

    % LME: main effects and interaction
    ok  = ~isnan(vals);
    tbl = table(categorical(mouse_geno(ok), {'WT','PS19'}), categorical(mouse_trt(ok), {'sal','lev'}), ...
        categorical(mouse_id(ok)), vals(ok), 'VariableNames', {'genotype','treatment','mouse','y'});
    lme = fitlme(tbl, 'y ~ genotype * treatment + (1|mouse)', 'DummyVarCoding', 'effects');
    A   = anova(lme, 'DFMethod', 'satterthwaite');
    pG  = A.pValue(strcmp(A.Term, 'genotype'));
    pT  = A.pValue(strcmp(A.Term, 'treatment'));
    pGT = A.pValue(strcmp(A.Term, 'genotype:treatment'));
    fprintf('\n== %s ==\n', ttl);
    fprintf('  LME (Satterthwaite): genotype %s, treatment %s, genotype x treatment %s\n', ...
        formatP(pG), formatP(pT), formatP(pGT));
    text(0.02, 0.98, sprintf('Genotype: %s\nTreatment: %s\nGenotype \\times Treatment: %s', ...
        formatP(pG), formatP(pT), formatP(pGT)), 'Units','normalized', ...
        'VerticalAlignment','top', 'FontSize', 9);

    % LME contrasts between the 4 groups (cell means), Holm across 6
    keys = ["WT_sal","WT_lev","PS19_sal","PS19_lev"];
    tbl.grp = categorical(string(tbl.genotype) + "_" + string(tbl.treatment), keys);
    lmeC = fitlme(tbl, 'y ~ -1 + grp + (1|mouse)', 'DummyVarCoding', 'full');
    cn   = string(lmeC.CoefficientNames);
    b    = fixedEffects(lmeC);
    pairs = nchoosek(1:4, 2);
    pRaw = nan(6,1); dif = nan(6,1);
    for k = 1:6
        i1 = find(cn == "grp_" + keys(pairs(k,1)));
        i2 = find(cn == "grp_" + keys(pairs(k,2)));
        if isempty(i1) || isempty(i2), continue; end
        H = zeros(1, numel(b)); H(i1) = 1; H(i2) = -1;
        pRaw(k) = coefTest(lmeC, H, 0, 'DFMethod', 'satterthwaite');
        dif(k)  = H * b;
    end
    pHolm = holmAdjust(pRaw);
    for k = 1:6
        fprintf('  %-8s vs %-8s: diff = %+.4g, %s (Holm)\n', keys(pairs(k,1)), keys(pairs(k,2)), ...
            dif(k), formatP(pHolm(k)));
    end

    % brackets: within-genotype (sal vs lev), then between genotypes
    yl = ylim; dy = 0.08 * (yl(2) - yl(1)); yTop = yl(2);
    show = [1 2; 3 4; 1 3; 2 4];          % box positions = rows of keys
    for r = 1:size(show,1)
        k = find(pairs(:,1) == show(r,1) & pairs(:,2) == show(r,2));
        if isnan(pHolm(k)), continue; end
        if r == 3, yTop = yTop + dy*0.3; end      % start a new level for the long brackets
        yBar = yTop + dy*0.5;
        drawBracket(show(r,:), yBar, dy, formatP(pHolm(k)));
        if r ~= 1, yTop = yBar + dy*0.6; end      % WT and PS19 sal-vs-lev share one level
    end
    ylim([yl(1), yTop + dy]);

    % ---- rows for the summary table ----
    metric = repmat(string(ttl), 9, 1);
    comparison = ["genotype"; "treatment"; "genotype x treatment"; ...
        keys(pairs(:,1))' + " vs " + keys(pairs(:,2))'];
    test = [repmat("LME (Satterthwaite)", 3, 1); repmat("LME contrast, Holm (6)", 6, 1)];
    difference = [nan(3,1); dif];
    p = [pG; pT; pGT; pHolm];
    p_text = strings(numel(p),1);
    for k = 1:numel(p), p_text(k) = formatP(p(k)); end
    S = table(metric, comparison, test, difference, p, p_text);
end

function S = plotDeltaMetricBox(vals, geno, ttl, ylab)
% 2-group boxplot for a paired-normalized metric (Lev - Sal per mouse).
% WT vs PS19: Mann-Whitney U (Wilcoxon rank-sum). Returns a summary-table row.
    colWT   = [0.20 0.44 0.84];
    colPS19 = [0.75 0.15 0.15];

    wtV = vals(strcmpi(geno,'WT'));   wtV = wtV(~isnan(wtV));
    psV = vals(strcmpi(geno,'PS19')); psV = psV(~isnan(psV));

    figure('Position',[500 500 550 500]); hold on; box on; grid on;
    gCat = categorical([repmat("WT", numel(wtV), 1); repmat("PS19", numel(psV), 1)], {'WT','PS19'});
    boxchart(gCat, [wtV; psV], 'MarkerStyle','none', 'BoxFaceColor',[0.4 0.4 0.4]);
    plot(1 + (rand(numel(wtV),1)-0.5)*0.15, wtV, 'o', 'Color', colWT,   'MarkerFaceColor', colWT,   'MarkerSize', 6);
    plot(2 + (rand(numel(psV),1)-0.5)*0.15, psV, 'o', 'Color', colPS19, 'MarkerFaceColor', colPS19, 'MarkerSize', 6);
    yline(0, ':k', 'HandleVisibility','off');
    ylabel(ylab); title(ttl);

    p = NaN;
    fprintf('\n== %s ==\n', ttl);
    if numel(wtV) >= 2 && numel(psV) >= 2
        p = ranksum(wtV, psV);
        fprintf('  WT (n=%d) median=%.4g, PS19 (n=%d) median=%.4g, Mann-Whitney %s\n', ...
            numel(wtV), median(wtV), numel(psV), median(psV), formatP(p));
        yl = ylim; dy = 0.08 * (yl(2) - yl(1));
        yBar = yl(2) + dy*0.4;
        drawBracket([1 2], yBar, dy, formatP(p));
        ylim([yl(1), yBar + dy*0.9]);
    else
        fprintf('  Not enough mice (n_WT=%d, n_PS19=%d).\n', numel(wtV), numel(psV));
    end
    S = table(string(ttl), "WT vs PS19", "Mann-Whitney U", median(wtV) - median(psV), p, formatP(p), ...
        'VariableNames', {'metric','comparison','test','difference','p','p_text'});
end

function drawBracket(x, yBar, dy, label)
% bracket between box positions x(1) and x(2) at height yBar, with a P-value label
    plot(x, [yBar yBar], 'k-', 'LineWidth', 1.2, 'HandleVisibility','off');
    plot([x(1) x(1)], [yBar-dy*0.2 yBar], 'k-', 'LineWidth', 1.2, 'HandleVisibility','off');
    plot([x(2) x(2)], [yBar-dy*0.2 yBar], 'k-', 'LineWidth', 1.2, 'HandleVisibility','off');
    text(mean(x), yBar + dy*0.05, label, 'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom', 'FontSize', 9);
end

function s = formatP(p)
% P-value text for figures: P < 0.0001 / P = 0.0003 / P = 0.012 / P = 0.45
    if isnan(p),        s = "n/a";
    elseif p < 0.0001,  s = "P < 0.0001";
    elseif p < 0.001,   s = sprintf("P = %.4f", p);
    else,               s = "P = " + string(num2str(p, '%.2g'));
    end
end

function pa = holmAdjust(p)
% Holm step-down adjustment; NaN entries are ignored.
    pa = nan(size(p));
    v = find(~isnan(p));
    m = numel(v);
    if m == 0, return; end
    [ps, ord] = sort(p(v));
    adj = min(1, cummax(ps(:) .* (m:-1:1)'));
    pa(v(ord)) = adj;
end

function q = bh_fdr(p)
% Benjamini-Hochberg FDR adjustment. Input p can contain NaN (skipped).
% Returns q-values in the same shape as p.
    origShape = size(p);
    p = p(:);
    valid = ~isnan(p);
    pv = p(valid);
    m  = numel(pv);
    if m == 0
        q = reshape(nan(size(p)), origShape); return;
    end
    [ps, si] = sort(pv);
    ranks = (1:m)';
    qs = ps .* m ./ ranks;
    qs = flipud(cummin(flipud(qs)));  
    qs = min(qs, 1);
    qOut = nan(size(pv));
    qOut(si) = qs;
    q = nan(size(p));
    q(valid) = qOut;
    q = reshape(q, origShape);
end

function plotTraces(t, mouse_mean, mouse_geno, mouse_trt, groups, ttl, stimDur, ylab)
    figure('Position',[200 200 1200 500]);
    plotTracesAx(gca, t, mouse_mean, mouse_geno, mouse_trt, groups, ttl, stimDur, ylab);
end

function plotTracesAx(ax, t, mouse_mean, mouse_geno, mouse_trt, groups, ttl, stimDur, ylab)
% Group mean +/- SE traces on one axis. SE bands use a pre-blended solid
% colour instead of FaceAlpha so the figure exports as pure vector.

    axes(ax);
    cla(ax);
    hold(ax, 'on');
    box(ax, 'on');
    grid(ax, 'on');

    % Painters renderer = pure vector export
    set(gcf, 'Renderer', 'painters');

    % Force t to a row vector so polygon concat behaves
    t = t(:)';

    nGroups = size(groups,1);
    hLines = gobjects(nGroups,1);
    labels = strings(nGroups,1);
    nPatches = 0;

    % Alpha simulated by blending band color with white
    alphaBlend = 0.35;   % effective transparency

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
            xShade = [t(v), fliplr(t(v))];
            yShade = [mu(v)+se(v), fliplr(mu(v)-se(v))];

            % Pre-blended color (no alpha) -> vector-safe
            bandColor = col*alphaBlend + [1 1 1]*(1 - alphaBlend);

            patch(ax, 'XData', xShade, 'YData', yShade, ...
                  'FaceColor', bandColor, ...
                  'EdgeColor', 'none', ...
                  'HandleVisibility','off');
            nPatches = nPatches + 1;
        end
        fprintf('  [%s]  %s-%s: median SE = %.4g, mean value ~ %.4g, %d patches drawn\n', ...
            ttl, geno, trt, median(se,'omitnan'), median(mu,'omitnan'), any(v));

        hLines(g) = plot(ax, t, mu, 'Color', col, 'LineWidth', 2, 'LineStyle', lsty);
        mouseHasData = any(~isnan(mouse_mean), 2);
        nMiceValid   = nnz(mask & mouseHasData);
        labels(g) = sprintf('%s-%s (n=%d)', geno, trt, nMiceValid);
    end
    fprintf('  --> %d patches drawn for "%s"\n', nPatches, ttl);

    xline(ax, 0,       '--k','Stim ON', 'HandleVisibility','off');
    xline(ax, stimDur, '--k','Stim OFF','HandleVisibility','off');
    xlabel(ax, 'Time (s)');
    ylabel(ax, ylab);
    title(ax, ttl);
    legend(ax, hLines, labels, 'Location','best'); legend(ax, 'boxoff');
end

function exportTraceMatrix(t, M, geno, trt, mid, name, outDir)
% (mouse x treatment) traces -> one CSV: time in column 1, one column per
% mouse-treatment. Group mean and SEM in the figures are the mean and SE
% across the columns of each group, so they recompute from this file.
    groups = {'WT','sal'; 'WT','lev'; 'PS19','sal'; 'PS19','lev'};
    T = table(t(:), 'VariableNames', {'time_s'});
    for g = 1:size(groups,1)
        rows = find(strcmpi(geno, groups{g,1}) & strcmpi(trt, groups{g,2}));
        for k = 1:numel(rows)
            if all(isnan(M(rows(k),:))), continue; end     % skip empty traces
            col = matlab.lang.makeValidName(sprintf('%s_%s_%s', ...
                  groups{g,1}, groups{g,2}, mid(rows(k))));
            T.(col) = M(rows(k), :)';
        end
    end
    fn = fullfile(outDir, sprintf('SourceData_%s_perMouse.csv', name));
    writetable(T, fn);
    fprintf('%s : %d time points, %d traces\n', fn, height(T), width(T)-1);
end

function exportDeltaMatrix(t, D, geno, mid, name, outDir)
% Paired delta traces (Lev - Sal), one row per mouse.
    T = table(t(:), 'VariableNames', {'time_s'});
    for gname = ["WT","PS19"]
        rows = find(geno == gname);
        for k = 1:numel(rows)
            if all(isnan(D(rows(k),:))), continue; end
            col = matlab.lang.makeValidName(sprintf('%s_%s', gname, mid(rows(k))));
            T.(col) = D(rows(k), :)';
        end
    end
    fn = fullfile(outDir, sprintf('SourceData_%s_perMouse.csv', name));
    writetable(T, fn);
    fprintf('%s : %d time points, %d mice\n', fn, height(T), width(T)-1);
end