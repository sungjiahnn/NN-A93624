%% couplingGroup.m
% Step 2 of the ensemble - vessel coupling analysis. Run after couplingSession.m has been
% run and saved in every session folder. Select the parent folder.
%
% Reads coupling_session.mat from each first-level session folder (sessions not yet
% saved are listed and skipped). Excluded events are left out.
%
% Output in the parent folder:
%   coupling_allEvents.csv, coupling_allPuffs.csv
%   coupling_perMouse.csv            per mouse: n events, mean AUC, fraction of puffs with
%                                    an ensemble, fraction of spontaneous events with dilation,
%                                    mean diameter change / peak ensemble
%   coupling_AUC_forPrism_nested.csv  AUC (% x s) of the events in aucSet; one column per mouse
%   coupling_ratio_forPrism_nested.csv events in eventSet (dDiam / peak); one column per mouse
%   coupling_scatter.fig / .pdf        % diameter change vs peak ensemble, linear fit +/- SE
%   coupling_scatter_paired.fig/.pdf, coupling_scatter_points_paired.csv,
%   coupling_ratio_paired_forPrism_nested.csv, paired fraction per genotype / mouse
%   coupling_stats.csv: LME versions of the nested t-tests (AUC, NVC index), slope comparison,
%                       and paired-fraction tests
%   -> nested t-tests in Prism (A = WT mice, B = PS19 mice)

clearvars

% Settings
eventSet = 'all';   % events for the scatter and the ratio:
                            % 'spontaneous' (not puff-evoked), 'puff', or 'all'
version  = '';              % '' = fixed 2% dilation (couplingSession.m)
                            % '_SD' = 2 SD dilation (couplingSession_SD.m)
pairedOnly = true;          % also make paired-only versions (events with >= dilation threshold)
                            % of the scatter and the NVC index, in addition to all events
aucVar   = 'aucAbove';      % 'aucAbove' (area above threshold) or 'aucTotal'
aucSet   = 'dilated';           % events for the AUC table: 'all', 'dilated' (paired),
                            % 'spontaneousDilated', or 'spontaneous'

% Collect
root = uigetdir(pwd, 'Select the parent folder (one subfolder per session)');
if isequal(root, 0), return; end
d = dir(root); d = d([d.isdir] & ~startsWith({d.name}, '.'));
E = table(); Pf = table(); notDone = strings(0);
for k = 1:numel(d)
    f = fullfile(root, d(k).name, ['coupling_session' version '.mat']);
    if ~isfile(f)
        if isfile(fullfile(root, d(k).name, 'matlab.mat')), notDone(end+1) = d(k).name; end 
        continue
    end
    L = load(f, 'E', 'P', 'session', 'mouse', 'genotype');
    E  = [E;  addInfo(L.E, L)]; 
    Pf = [Pf; addInfo(L.P, L)];
end
if ~isempty(notDone)
    fprintf('Not saved yet (skipped): %s\n', strjoin(notDone, ', '));
end
if isempty(E), error('No coupling_session.mat found.'); end
nExcl = nnz(E.excluded);
E = E(~E.excluded, :);
fprintf('%d sessions, %d events (%d excluded), %d puffs\n', ...
    numel(unique(E.session)), height(E), nExcl, height(Pf));
writetable(E,  fullfile(root, ['coupling_allEvents' version '.csv']));
writetable(Pf, fullfile(root, ['coupling_allPuffs' version '.csv']));

switch eventSet
    case 'spontaneous', useE = ~E.puffEvoked;
    case 'puff',        useE =  E.puffEvoked;
    otherwise,          useE = true(height(E), 1);
end
useE = useE & ~isnan(E.dDiam);

% Per mouse
[g, mouse, geno] = findgroups(E.mouse, E.genotype);
M = table(mouse, geno, splitapply(@(s) numel(unique(s)), E.session, g), splitapply(@numel, E.peak, g), ...
    splitapply(@mean, E.(aucVar), g), 'VariableNames', {'mouse','genotype','nSessions','nEvents','meanAUC'});
for i = 1:height(M)
    inM = E.mouse == M.mouse(i);
    M.fracPuffsWithEnsemble(i) = mean(Pf.ensemble(Pf.mouse == M.mouse(i)));
    sp = inM & ~E.puffEvoked & ~isnan(E.dDiam);
    M.nSpontEvents(i)     = nnz(sp);
    M.fracSpontDilated(i) = mean(E.dilated(sp));
    M.meanRatio(i)        = mean(E.ratio(inM & useE), 'omitnan');
end
M = sortrows(M, {'genotype','mouse'}, {'descend','ascend'});      % WT first
disp(M)
writetable(M, fullfile(root, ['coupling_perMouse' version '.csv']));

% Scatter points (x = peak ensemble %, y = % diameter change, y/x = ratio)
SP = E(useE, {'session','mouse','genotype','event','peak','dDiam','ratio'});
SP.Properties.VariableNames(5:7) = {'x_peakEnsemblePct','y_dDiamPct','y_over_x'};
writetable(SP, fullfile(root, ['coupling_scatter_points' version '.csv']));

% Prism nested tables
switch aucSet
    case 'dilated',            useA = E.dilated;
    case 'spontaneousDilated', useA = E.dilated & ~E.puffEvoked;
    case 'spontaneous',        useA = ~E.puffEvoked;
    otherwise,                 useA = true(height(E), 1);
end
writeNested(fullfile(root, sprintf('coupling_AUC_%s_forPrism_nested%s.csv', aucSet, version)), E, useA, aucVar, M);
fprintf('AUC table: %s events (%d)\n', aucSet, nnz(useA));
writeNested(fullfile(root, ['coupling_ratio_forPrism_nested' version '.csv']), E, useE, 'ratio', M);

% Scatter + regression (+/- 1 SE of the fitted line), per genotype
scatterFit(E, useE, sprintf('Ensemble events (%s, all)', eventSet), ...
    fullfile(root, ['coupling_scatter' version]));

% Paired-only versions 
if pairedOnly
    useP = useE & E.dilated;
    fprintf('\n--- Paired fraction (%s events followed by dilation) ---\n', eventSet);
    for gname = ["WT","PS19"]
        sg = useE & E.genotype == gname;
        fprintf('%-4s: %d / %d events paired (%.1f%%)\n', gname, nnz(sg & E.dilated), nnz(sg), ...
            100 * nnz(sg & E.dilated) / max(nnz(sg), 1));
    end
    for i = 1:height(M)
        inM = E.mouse == M.mouse(i);
        M.fracPaired_eventSet(i) = mean(E.dilated(inM & useE));
    end
    disp(M(:, {'mouse','genotype','fracPaired_eventSet'}))
    writetable(M, fullfile(root, ['coupling_perMouse' version '.csv']));

    SPp = SP(E.dilated(useE), :);
    writetable(SPp, fullfile(root, ['coupling_scatter_points_paired' version '.csv']));
    writeNested(fullfile(root, ['coupling_ratio_paired_forPrism_nested' version '.csv']), E, useP, 'ratio', M);
    scatterFit(E, useP, sprintf('Ensemble events (%s, paired only)', eventSet), ...
        fullfile(root, ['coupling_scatter_paired' version]));
end

% y ~ genotype + (1|mouse) for the nested comparisons;
% y ~ peak * genotype + (1 + peak | mouse) for the slope comparison
ST = table();
ST = [ST; nestedLME(E(useA, :), aucVar, sprintf('AUC (%s events)', aucSet))];
ST = [ST; nestedLME(E(useE, :), 'ratio', sprintf('NVC index (%s, all)', eventSet))];
ST = [ST; slopeLME(E(useE, :), sprintf('slope peak x genotype (%s, all)', eventSet))];
if pairedOnly
    ST = [ST; nestedLME(E(useP, :), 'ratio', sprintf('NVC index (%s, paired only)', eventSet))];
    ST = [ST; slopeLME(E(useP, :), sprintf('slope peak x genotype (%s, paired only)', eventSet))];
    % paired fraction: logistic mixed model on events, and Mann-Whitney / Welch on mouse fractions
    ST = [ST; pairedFractionTests(E(useE, :), M, sprintf('paired fraction (%s)', eventSet))];
end
disp(ST)
writetable(ST, fullfile(root, ['coupling_stats' version '.csv']));

fprintf('Saved results in %s\n', root);

%% ---------- local functions ----------
function scatterFit(E, sel0, ttl, outBase)
% scatter of % diameter change vs peak ensemble, linear fit +/- 1 SE per genotype
    cols = struct('WT', [0 0.45 0.85], 'PS19', [0.85 0.2 0.2]);
    f = figure('Color', 'w', 'Position', [200 200 560 480]); hold on
    h = gobjects(0); lab = strings(0);
    fprintf('\n%s\n', ttl);
    for gname = ["WT","PS19"]
        sel = sel0 & E.genotype == gname;
        x = E.peak(sel); y = E.dDiam(sel);
        if numel(x) < 3, continue; end
        scatter(x, y, 25, cols.(gname), 'filled', 'MarkerFaceAlpha', 0.5, 'HandleVisibility', 'off');
        mdl = fitlm(x, y);
        xg = linspace(min(x), max(x), 100)';
        [yf, yci] = predict(mdl, xg, 'Alpha', 0.3173);
        fill([xg; flipud(xg)], [yci(:,1); flipud(yci(:,2))], cols.(gname), ...
            'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        h(end+1) = plot(xg, yf, 'Color', cols.(gname), 'LineWidth', 2);
        b = mdl.Coefficients;
        lab(end+1) = sprintf('%s: slope %.3f, R^2 = %.2f, P = %.3g (%d events, %d mice)', gname, ...
            b.Estimate(2), mdl.Rsquared.Ordinary, b.pValue(2), numel(x), numel(unique(E.mouse(sel)))); 
        fprintf('  %s\n', lab(end));
    end
    yline(0, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    xlabel('Peak ensemble (% cells active)'); ylabel('Vessel diameter change (%)');
    title(ttl, 'FontWeight', 'normal');
    if ~isempty(h), legend(h, lab, 'Location', 'northoutside', 'Box', 'off'); end
    box off
    savefig(f, [outBase '.fig']);
    exportgraphics(f, [outBase '.pdf'], 'ContentType', 'vector');
end

function T = addInfo(T, L)
    n = height(T);
    T.session  = repmat(string(L.session), n, 1);
    T.mouse    = repmat(string(L.mouse), n, 1);
    T.genotype = repmat(string(L.genotype), n, 1);
    T = movevars(T, {'session','mouse','genotype'}, 'Before', 1);
end

function writeNested(file, E, use, var, M)
% one column per mouse (WT first), selected events as rows
    names = M.genotype + "_" + M.mouse;
    vals = arrayfun(@(i) E.(var)(use & E.mouse == M.mouse(i) & ~isnan(E.(var))), ...
        (1:height(M))', 'UniformOutput', false);
    nMax = max([cellfun(@numel, vals); 1]);
    out = cell(nMax + 1, height(M));
    out(1, :) = cellstr(names'); out(2:end, :) = {''};
    for j = 1:height(M), out(1 + (1:numel(vals{j})), j) = num2cell(vals{j}); end
    writecell(out, file);
end

function R = nestedLME(T, yName, label)
% y ~ genotype + (1|mouse): genotype difference with events nested within mice
    T = T(~isnan(T.(yName)), :);
    T.y = T.(yName); T.g = categorical(T.genotype, ["WT","PS19"]); T.m = categorical(T.mouse);
    lme = fitlme(T, 'y ~ g + (1|m)', 'FitMethod', 'REML');
    A = anova(lme, 'DFMethod', 'satterthwaite'); k = strcmp(A.Term, 'g');
    mW = mean(T.y(T.g == "WT")); mP = mean(T.y(T.g == "PS19"));
    R = table(string(label), "LME y ~ genotype + (1|mouse)", height(T), A.FStat(k), A.DF2(k), A.pValue(k), ...
        string(sprintf("WT %.3g, PS19 %.3g (event means)", mW, mP)), ...
        'VariableNames', {'analysis','model','nEvents','F','df2','p','note'});
end

function R = slopeLME(T, label)
% dDiam ~ peak * genotype with random intercept + slope per mouse (fallback: intercept only)
    T = T(~isnan(T.dDiam), :);
    T.x = T.peak; T.y = T.dDiam; T.g = categorical(T.genotype, ["WT","PS19"]); T.m = categorical(T.mouse);
    lastwarn('');
    model = "y ~ x * g + (1 + x | m)";
    lme = fitlme(T, char(model), 'FitMethod', 'REML');
    if ~isempty(lastwarn)                               % singular / not converged
        model = "y ~ x * g + (1 | m)";
        lme = fitlme(T, char(model), 'FitMethod', 'REML');
    end
    A = anova(lme, 'DFMethod', 'satterthwaite');
    kI = strcmp(A.Term, 'x:g') | strcmp(A.Term, 'g:x'); kX = strcmp(A.Term, 'x');
    b = fixedEffects(lme); n = string(lme.CoefficientNames);
    sW = b(n == "x"); sP = sW + b(n == "g_PS19:x" | n == "x:g_PS19");
    R = table(string(label), model, height(T), A.FStat(kI), A.DF2(kI), A.pValue(kI), ...
        string(sprintf("slopes WT %.3f, PS19 %.3f; overall slope P = %.3g", sW, sP, A.pValue(kX))), ...
        'VariableNames', {'analysis','model','nEvents','F','df2','p','note'});
end

function R = pairedFractionTests(T, M, label)
% dilated (0/1) ~ genotype + (1|mouse) (binomial GLME); plus tests on per-mouse fractions
    T = T(~isnan(T.dDiam), :);
    T.d = double(T.dilated); T.g = categorical(T.genotype, ["WT","PS19"]); T.m = categorical(T.mouse);
    R = table();
    try
        glme = fitglme(T, 'd ~ g + (1|m)', 'Distribution', 'Binomial');
        c = glme.Coefficients; k = strcmp(c.Name, 'g_PS19');
        R = [R; table(string(label), "GLME binomial d ~ genotype + (1|mouse)", height(T), c.tStat(k), c.DF(k), ...
            c.pValue(k), string(sprintf("log-odds PS19 vs WT %.2f", c.Estimate(k))), ...
            'VariableNames', {'analysis','model','nEvents','F','df2','p','note'})];
    catch err
        fprintf('GLME for paired fraction did not run: %s\n', err.message);
    end
    w = M.fracPaired_eventSet(M.genotype == "WT"); q = M.fracPaired_eventSet(M.genotype == "PS19");
    [~, pT, ~, st] = ttest2(w, q, 'Vartype', 'unequal');
    R = [R; table(string(label), "Welch t-test, mouse fractions", height(T), st.tstat, st.df, pT, ...
        string(sprintf("WT %.2f, PS19 %.2f (mean of mice)", mean(w), mean(q))), ...
        'VariableNames', {'analysis','model','nEvents','F','df2','p','note'})];
    R = [R; table(string(label), "Mann-Whitney, mouse fractions", height(T), NaN, NaN, ranksum(w, q), ...
        "", 'VariableNames', {'analysis','model','nEvents','F','df2','p','note'})];
end
