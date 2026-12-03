%% ===== NADH Trace Analysis: Genotype x Treatment (30-sec and 5-sec stim) =====
% Sung Ji Ahn
%
% Excel file has two sheets:
%   Sheet 1 : 30-second stimulation
%   Sheet 2 : 5-second stimulation
%
% For each sheet:
%   Figure A: 4-group mean +/- SEM traces (WT-sal, WT-lev, PS19-sal, PS19-lev)
%   Figure B: boxchart of mean NADH in a post-stim window per group
%
% Statistics (window mean per mouse-treatment):
%   LME: nadh ~ genotype * treatment + (1|mouse), Satterthwaite df.
%   Figure B shows the genotype / treatment / interaction P values (top left) and
%   brackets from LME contrasts between the 4 groups, Holm-corrected across all
%   6 pairwise comparisons (4 drawn: WT sal-lev, PS19 sal-lev, WT vs PS19 per
%   treatment). All P values are saved to NADH_stats_summary.csv.

clear; clc; close all;

%% USER SETTINGS
filename = 'SR101_NADH_30sec_lev.xlsx';  

% ---- Per-sheet settings ----
%   sheetIdx        : sheet number in the workbook
%   col_start/end   : first / last NADH time-series columns
%   stimOnsetSec    : header time value where stim starts (subtracted -> t=0)
%   stimDur         : stimulation length (s), used for Stim ON/OFF markers and title
%   winStart/winEnd : post-stim window (in re-zeroed time) for the boxchart
%   name            : label used in plot titles
sheets(1) = struct('sheetIdx',1,'col_start',9,'col_end',89, ...
                   'stimOnsetSec',15,'stimDur',30, ...
                   'winStart',35,'winEnd',50,'name','30-sec stim');
sheets(2) = struct('sheetIdx',2,'col_start',9,'col_end',45, ...
                   'stimOnsetSec',10,'stimDur',5, ...
                   'winStart',15,'winEnd',20,'name','5-sec stim');

% 4 groups (genotype, treatment, color, line style)
groups = {
    'WT',   'sal', [0.20 0.44 0.84], '-' ;   % dark blue, solid
    'WT',   'lev', [0.55 0.75 0.95], '--';   % light blue, dashed
    'PS19', 'sal', [0.75 0.15 0.15], '-' ;   % dark red, solid
    'PS19', 'lev', [0.95 0.55 0.35], '--';   % orange, dashed
};

%%  Loop over sheets 
exportFile = 'NADH_window_values_for_Prism.xlsx';
if exist(exportFile, 'file'), delete(exportFile); end

statsAll = table();
for s = 1:numel(sheets)
    cfg = sheets(s);
    fprintf('\n===== Processing %s (sheet %d) =====\n', cfg.name, cfg.sheetIdx);

    [t, mouse_mean, mouse_geno, mouse_trt, mouse_id] = loadSheet(filename, cfg);

    % Trace plot (Fig A)
    plotTraces(t, mouse_mean, mouse_geno, mouse_trt, groups, cfg);

    % Statistics (LME + Holm contrasts), then the window plot with those P values
    win = t >= cfg.winStart & t <= cfg.winEnd;
    winMean = mean(mouse_mean(:, win), 2, 'omitnan');
    st = nadhLME(winMean, mouse_geno, mouse_trt, mouse_id, cfg);
    statsAll = [statsAll; st.table]; %#ok<AGROW>

    % Post-stim window comparison (Fig B)
    plotWindow(t, mouse_mean, mouse_geno, mouse_trt, mouse_id, groups, cfg, st);

    % Descriptive summary + supplementary nonparametric tests
    runStats(t, mouse_mean, mouse_geno, mouse_trt, mouse_id, groups, cfg);

    % Export raw per-mouse window values to Excel (Prism-friendly)
    sheetTag = matlab.lang.makeValidName(sprintf('%s_win_%g_%g', cfg.name, cfg.winStart, cfg.winEnd));
    writeNADHGroupedSheet(exportFile, sheetTag, winMean, mouse_geno, mouse_trt, mouse_id);

    exportNADHTraces(t, mouse_mean, mouse_geno, mouse_trt, mouse_id, cfg, pwd);
end

fprintf('\n===== Summary of all P values (also saved to NADH_stats_summary.csv) =====\n');
disp(statsAll);
writetable(statsAll, 'NADH_stats_summary.csv');

fprintf('\nExported per-mouse window values to %s\n', exportFile);
disp('Done.');

%% ================================================================
function [t, mouse_mean, mouse_geno, mouse_trt, mouse_id] = loadSheet(filename, cfg)
    C       = readcell(filename, 'Sheet', cfg.sheetIdx);
    headers = string(C(1,:));
    data    = C(2:end,:);

    col_mouse     = find(strcmpi(headers, 'mouse'));
    col_genotype  = find(strcmpi(headers, 'genotype'));
    col_treatment = find(strcmpi(headers, 'treatment'));
    if isempty(col_mouse) || isempty(col_genotype) || isempty(col_treatment)
        error('Sheet %d missing mouse/genotype/treatment columns.', cfg.sheetIdx);
    end

    mouseID   = string(data(:, col_mouse));
    genotype  = string(data(:, col_genotype));
    treatment = lower(string(data(:, col_treatment)));

    NADH_mat  = cellfun(@(x) str2double(string(x)), data(:, cfg.col_start:cfg.col_end));

    % Time vector
    t = str2double(string(C(1, cfg.col_start:cfg.col_end)))*1000;
    t = t - cfg.stimOnsetSec;

    % Average per (mouse, treatment)
    mouseTrtKey = mouseID + "_" + treatment;
    [ukeys, ~, ki] = unique(mouseTrtKey);
    nU = numel(ukeys);

    mouse_mean = nan(nU, numel(t));
    mouse_geno = strings(nU,1);
    mouse_trt  = strings(nU,1);
    mouse_id   = strings(nU,1);

    for i = 1:nU
        mask            = ki == i;
        mouse_mean(i,:) = mean(NADH_mat(mask,:), 1, 'omitnan');
        idx             = find(mask, 1);
        mouse_id(i)     = mouseID(idx);
        mouse_geno(i)   = genotype(idx);
        mouse_trt(i)    = treatment(idx);
    end

    fprintf('  %d mouse-treatment traces loaded (%d unique mice).\n', ...
        nU, numel(unique(mouseID)));
end

function plotTraces(t, mouse_mean, mouse_geno, mouse_trt, groups, cfg)
    nGroups = size(groups,1);
    figure('Position', [100 100 1200 500]); hold on; box on; grid on;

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
        labels(g) = sprintf('%s-%s (n=%d)', geno, trt, nnz(mask));
    end

    xline(0,          '--k','Stim ON', 'HandleVisibility','off');
    xline(cfg.stimDur,'--k','Stim OFF','HandleVisibility','off');
    xlabel('Time (s)');
    ylabel('Normalized NADH signal (a.u.)');
    title(sprintf('NADH Transients: Genotype x Treatment (%s)', cfg.name));
    legend(hLines, labels, 'Location','best'); legend boxoff;
end

function plotWindow(t, mouse_mean, mouse_geno, mouse_trt, mouse_id, groups, cfg, st)
    nGroups = size(groups,1);
    win     = t >= cfg.winStart & t <= cfg.winEnd;

    groupLabels = strings(0,1);
    winValues   = [];
    xColors     = zeros(nGroups, 3);

    for g = 1:nGroups
        geno = groups{g,1};
        trt  = groups{g,2};
        mask = strcmpi(mouse_geno, geno) & strcmpi(mouse_trt, trt);
        vals = mean(mouse_mean(mask, win), 2, 'omitnan');

        winValues   = [winValues; vals];
        groupLabels = [groupLabels; ...
            repmat(string(sprintf('%s-%s', geno, trt)), numel(vals), 1)];
        xColors(g,:) = groups{g,3};
    end

    order = strings(nGroups,1);
    for g = 1:nGroups
        order(g) = sprintf('%s-%s', groups{g,1}, groups{g,2});
    end

    figure('Position',[400 200 700 500]); hold on; box on; grid on;
    boxchart(categorical(groupLabels, order), winValues, ...
        'MarkerStyle','none', 'BoxFaceColor',[0.4 0.4 0.4]);

    % overlay individual mouse points
    for g = 1:nGroups
        geno = groups{g,1};
        trt  = groups{g,2};
        mask = strcmpi(mouse_geno, geno) & strcmpi(mouse_trt, trt);
        vals = mean(mouse_mean(mask, win), 2, 'omitnan');
        xj = g + (rand(numel(vals),1)-0.5)*0.15;
        plot(xj, vals, 'o', 'Color', xColors(g,:), ...
            'MarkerFaceColor', xColors(g,:), 'MarkerSize',6);
    end

    ylabel(sprintf('Mean NADH (%g-%g s)', cfg.winStart, cfg.winEnd));
    title(sprintf('%s: group comparison, %g-%g s window', ...
        cfg.name, cfg.winStart, cfg.winEnd));

    % LME main effects / interaction (top left) and Holm-corrected contrast brackets
    text(0.02, 0.98, sprintf('Genotype: %s\nTreatment: %s\nGenotype \\times Treatment: %s', ...
        formatP(st.pG), formatP(st.pT), formatP(st.pGT)), 'Units','normalized', ...
        'VerticalAlignment','top', 'FontSize', 9);

    yl = ylim; dy = 0.08 * (yl(2) - yl(1)); yTop = yl(2);
    show = [1 2; 3 4; 1 3; 2 4];          % box positions: WT-sal, WT-lev, PS19-sal, PS19-lev
    for r = 1:size(show,1)
        k = find(st.pairs(:,1) == show(r,1) & st.pairs(:,2) == show(r,2));
        if isnan(st.pHolm(k)), continue; end
        if r == 3, yTop = yTop + dy*0.3; end      % new level for the long brackets
        yBar = yTop + dy*0.5;
        drawBracket(show(r,:), yBar, dy, formatP(st.pHolm(k)));
        if r ~= 1, yTop = yBar + dy*0.6; end      % WT and PS19 sal-vs-lev share one level
    end
    ylim([yl(1), yTop + dy]);
end

function st = nadhLME(winMean, mouse_geno, mouse_trt, mouse_id, cfg)
% LME on window means: nadh ~ genotype * treatment + (1|mouse), Satterthwaite df,
% plus contrasts between the 4 groups (cell means), Holm-corrected across 6.
    ok  = ~isnan(winMean);
    tbl = table(categorical(mouse_geno(ok), {'WT','PS19'}), categorical(mouse_trt(ok), {'sal','lev'}), ...
        categorical(mouse_id(ok)), winMean(ok), 'VariableNames', {'genotype','treatment','mouse','nadh'});
    lme = fitlme(tbl, 'nadh ~ genotype * treatment + (1|mouse)', 'DummyVarCoding', 'effects');
    A   = anova(lme, 'DFMethod', 'satterthwaite');
    st.pG  = A.pValue(strcmp(A.Term, 'genotype'));
    st.pT  = A.pValue(strcmp(A.Term, 'treatment'));
    st.pGT = A.pValue(strcmp(A.Term, 'genotype:treatment'));
    fprintf('\n-- %s: LME nadh ~ genotype * treatment + (1|mouse), Satterthwaite df --\n', cfg.name);
    disp(A);

    keys = ["WT_sal","WT_lev","PS19_sal","PS19_lev"];
    tbl.grp = categorical(string(tbl.genotype) + "_" + string(tbl.treatment), keys);
    lmeC = fitlme(tbl, 'nadh ~ -1 + grp + (1|mouse)', 'DummyVarCoding', 'full');
    cn = string(lmeC.CoefficientNames);
    b  = fixedEffects(lmeC);
    st.pairs = nchoosek(1:4, 2);
    pRaw = nan(6,1); dif = nan(6,1);
    for k = 1:6
        i1 = find(cn == "grp_" + keys(st.pairs(k,1)));
        i2 = find(cn == "grp_" + keys(st.pairs(k,2)));
        if isempty(i1) || isempty(i2), continue; end
        H = zeros(1, numel(b)); H(i1) = 1; H(i2) = -1;
        pRaw(k) = coefTest(lmeC, H, 0, 'DFMethod', 'satterthwaite');
        dif(k)  = H * b;
    end
    st.pHolm = holmAdjust(pRaw);
    fprintf('-- %s: LME contrasts between groups (Satterthwaite, Holm across 6) --\n', cfg.name);
    for k = 1:6
        fprintf('  %-8s vs %-8s: diff = %+.4g, %s\n', keys(st.pairs(k,1)), keys(st.pairs(k,2)), ...
            dif(k), formatP(st.pHolm(k)));
    end

    % rows for the summary csv
    label = sprintf('%s, window %g-%g s', cfg.name, cfg.winStart, cfg.winEnd);
    metric = repmat(string(label), 9, 1);
    comparison = ["genotype"; "treatment"; "genotype x treatment"; ...
        keys(st.pairs(:,1))' + " vs " + keys(st.pairs(:,2))'];
    test = [repmat("LME (Satterthwaite)", 3, 1); repmat("LME contrast, Holm (6)", 6, 1)];
    difference = [nan(3,1); dif];
    p = [st.pG; st.pT; st.pGT; st.pHolm];
    p_text = strings(numel(p),1);
    for k = 1:numel(p), p_text(k) = formatP(p(k)); end
    st.table = table(metric, comparison, test, difference, p, p_text);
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


function writeNADHGroupedSheet(fname, sheetName, vals, geno, trt, mid)
% Prism: 4 columns (WT-sal, WT-lev, PS19-sal, PS19-lev)
    genos = {'WT','PS19'}; trts = {'sal','lev'};
    cols = struct(); ids = struct();
    maxLen = 0;
    colNames = {};
    for gg = 1:2
        for tt = 1:2
            key  = sprintf('%s_%s', genos{gg}, trts{tt});
            mask = strcmpi(geno, genos{gg}) & strcmpi(trt, trts{tt});
            v = vals(mask); m = mid(mask);
            keep = ~isnan(v);
            v = v(keep); m = m(keep);
            cols.(key) = v;
            ids.(key)  = m;
            maxLen = max(maxLen, numel(v));
            colNames{end+1} = key; 
        end
    end
    % Values table (padded with NaN)
    T = table();
    for k = 1:numel(colNames)
        v = cols.(colNames{k});
        v = [v; nan(maxLen - numel(v), 1)]; 
        T.(colNames{k}) = v;
    end
    writetable(T, fname, 'Sheet', sheetName);

    % Sister sheet with mouse IDs (same layout)
    Tid = table();
    for k = 1:numel(colNames)
        m = ids.(colNames{k});
        m = [string(m); repmat("", maxLen - numel(m), 1)]; 
        Tid.(colNames{k}) = m;
    end
    writetable(Tid, fname, 'Sheet', [sheetName '_mouseIDs']);
end

function [sal, lev, ok] = pairByMouse(mouse_mean, mouse_geno, mouse_trt, mouse_id, geno, win)
    gmask = strcmpi(mouse_geno, geno);
    ids   = unique(mouse_id(gmask));
    sal = []; lev = [];
    for i = 1:numel(ids)
        s = strcmpi(mouse_id, ids(i)) & gmask & strcmpi(mouse_trt, 'sal');
        l = strcmpi(mouse_id, ids(i)) & gmask & strcmpi(mouse_trt, 'lev');
        if any(s) && any(l)
            sal(end+1,1) = mean(mouse_mean(find(s,1), win), 2, 'omitnan');
            lev(end+1,1) = mean(mouse_mean(find(l,1), win), 2, 'omitnan');
        end
    end
    ok = numel(sal) >= 2;
end


function runStats(t, mouse_mean, mouse_geno, mouse_trt, mouse_id, groups, cfg)
    win = t >= cfg.winStart & t <= cfg.winEnd;
    winMean = mean(mouse_mean(:, win), 2, 'omitnan');

    % Descriptive summary 
    fprintf('\n-- %s: descriptive summary of window mean (%g-%g s) --\n', ...
        cfg.name, cfg.winStart, cfg.winEnd);
    descTbl = table('Size',[0 5], ...
        'VariableTypes',{'string','string','double','double','double'}, ...
        'VariableNames',{'Genotype','Treatment','n_mice','mean','sd'});
    for g = 1:size(groups,1)
        geno = groups{g,1}; trt = groups{g,2};
        mask = strcmpi(mouse_geno, geno) & strcmpi(mouse_trt, trt);
        vals = winMean(mask);
        descTbl = [descTbl; {geno, trt, nnz(mask), mean(vals,'omitnan'), std(vals,'omitnan')}];
    end
    disp(descTbl);

    % (LME + Holm contrasts are computed in nadhLME and shown on the plot)

    % Supplementary: paired Wilcoxon, sal vs lev per genotype 
    fprintf('\n-- %s: paired Wilcoxon (Sal vs Lev) per genotype --\n', cfg.name);
    for gname = ["WT","PS19"]
        [sal, lev, ok] = pairByMouse(mouse_mean, mouse_geno, mouse_trt, mouse_id, gname, win);
        if ok
            p = signrank(sal, lev);
            fprintf('  %s: n=%d paired mice, median(Sal)=%.4f, median(Lev)=%.4f, p=%.4f (%s)\n', ...
                gname, numel(sal), median(sal), median(lev), p, pToStars(p));
        else
            fprintf('  %s: not enough paired mice (n=%d).\n', gname, numel(sal));
        end
    end

    % Unpaired WT vs PS19 within each treatment
    fprintf('\n-- %s: WT vs PS19 per treatment (unpaired rank-sum) --\n', cfg.name);
    for trt = ["sal","lev"]
        wtV = winMean(strcmpi(mouse_geno,'WT')   & strcmpi(mouse_trt, trt));
        psV = winMean(strcmpi(mouse_geno,'PS19') & strcmpi(mouse_trt, trt));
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

    % Between-genotype: Wilcoxon rank-sum on (lev - sal) delta 
    fprintf('\n-- %s: WT vs PS19 comparison of (Lev - Sal) delta --\n', cfg.name);
    [deltaWT,   nWT]   = deltaByGenotype(mouse_mean, mouse_geno, mouse_trt, mouse_id, 'WT',   win);
    [deltaPS19, nPS19] = deltaByGenotype(mouse_mean, mouse_geno, mouse_trt, mouse_id, 'PS19', win);
    if numel(deltaWT) >= 2 && numel(deltaPS19) >= 2
        p = ranksum(deltaWT, deltaPS19);
        fprintf('  WT (n=%d) delta median=%.4f, PS19 (n=%d) delta median=%.4f, p=%.4f (%s)\n', ...
            nWT, median(deltaWT), nPS19, median(deltaPS19), p, pToStars(p));
    else
        fprintf('  Not enough paired mice per genotype for between-group comparison.\n');
    end
end

function [delta, n] = deltaByGenotype(mouse_mean, mouse_geno, mouse_trt, mouse_id, geno, win)
    [sal, lev, ok] = pairByMouse(mouse_mean, mouse_geno, mouse_trt, mouse_id, geno, win);
    if ok
        delta = lev - sal;
        n = numel(delta);
    else
        delta = []; n = numel(sal);
    end
end

function exportNADHTraces(t, mouse_mean, mouse_geno, mouse_trt, mouse_id, cfg, outDir)
% Per-mouse NADH traces: time in column 1, one column per mouse-treatment.
% The group mean and SE in the trace figure are the mean and SE across the
% columns of each group, so they recompute from this file.
    groups = {'WT','sal'; 'WT','lev'; 'PS19','sal'; 'PS19','lev'};
    T = table(t(:), 'VariableNames', {'time_s'});
    for g = 1:size(groups,1)
        rows = find(strcmpi(mouse_geno, groups{g,1}) & strcmpi(mouse_trt, groups{g,2}));
        for k = 1:numel(rows)
            if all(isnan(mouse_mean(rows(k),:))), continue; end
            col = matlab.lang.makeValidName(sprintf('%s_%s_%s', ...
                  groups{g,1}, groups{g,2}, mouse_id(rows(k))));
            T.(col) = mouse_mean(rows(k), :)';
        end
    end
    tag = matlab.lang.makeValidName(cfg.name);      
    fn  = fullfile(outDir, sprintf('SourceData_NADH_%s_perMouse.csv', tag));
    writetable(T, fn);
    fprintf('  %s : %d time points, %d traces\n', fn, height(T), width(T)-1);
end