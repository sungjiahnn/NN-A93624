function out = rhoMouseLevelStats(perMouseCsv)
% rhoMouseLevelStats  Genotype x treatment stats on ONE value per mouse per condition.
%
%   out = rhoMouseLevelStats                 
%   out = rhoMouseLevelStats(perMouseCsv)
%
% Input: rho_perMouse_<signal>.csv written by run_rhoCDF.m, with one row
% per mouse per group and a medianRho column. 
% The unit of analysis is the mouse, so FOVs from one mouse cannot be treated as
% independent observations.
%
% What this runs:
%   1) a mouse-level LME, medianRho ~ genotype*lev + (1|mouse), Satterthwaite df.
%      With the same mice under vehicle and LEV this is the matched (repeated-measures)
%      two-way model; mice recorded in only one condition still contribute.
%   2) the primary comparison: WT vs PS19 in vehicle only (Welch t-test and Mann-Whitney,
%      one value per mouse). No multiple-comparison correction, because it is one
%      pre-specified comparison 
%   3) the treatment comparison: vehicle vs LEV within each genotype, paired where the
%      same mouse has both (paired t-test and Wilcoxon signed rank), otherwise unpaired.
%
% out: struct with the LME, its anova table, and the test results.

if nargin < 1 || isempty(perMouseCsv)
    [f, pth] = uigetfile('rho_perMouse_*.csv', 'Select rho_perMouse_<signal>.csv');
    if isequal(f, 0), out = []; return; end
    perMouseCsv = fullfile(pth, f);
end
T = readtable(perMouseCsv, 'TextType', 'string');
if ~ismember('medianRho', T.Properties.VariableNames)
    error('%s has no medianRho column.', perMouseCsv);
end
if ~ismember('group', T.Properties.VariableNames)
    error('%s has no group column (expected WT / WT_lev / PS19 / PS19_lev).', perMouseCsv);
end
if ~ismember('mouse', T.Properties.VariableNames)
    error('%s has no mouse column.', perMouseCsv);
end
T = T(~isnan(T.medianRho), :);
T.group = string(T.group); T.mouse = string(T.mouse);

% genotype and treatment from the group name
T.genotype = repmat("WT", height(T), 1);
T.genotype(startsWith(T.group, "PS19")) = "PS19";
T.lev = endsWith(T.group, "_lev");

gList = unique(T.group);
fprintf('%d rows from %d mice:', height(T), numel(unique(T.mouse)));
for k = 1:numel(gList)
    fprintf(' %s %d;', gList(k), nnz(T.group == gList(k)));
end
fprintf('\n');
disp(groupsummary(T, 'group', {'mean','std'}, 'medianRho'))   % GroupCount gives n

% 1) mouse-level LME (matched on mouse where both conditions exist)
D = T;
D.genotypeC = categorical(D.genotype, {'WT','PS19'});
D.levC      = categorical(D.lev, [false true], {'veh','lev'});
D.mouseC    = categorical(D.mouse);
lme = fitlme(D, 'medianRho ~ genotypeC*levC + (1|mouseC)', 'DummyVarCoding', 'effects', ...
    'FitMethod', 'REML');
A = anova(lme, 'DFMethod', 'satterthwaite');
fprintf('\n--- Mouse-level LME: medianRho ~ genotype x treatment + (1|mouse), Satterthwaite df ---\n');
disp(A)
[psi, mse] = covarianceParameters(lme);
fprintf('Random effect SD (mouse) = %.4g, residual SD = %.4g\n', sqrt(psi{1}), sqrt(mse));
if sqrt(psi{1}) < 1e-6
    fprintf(['Mouse variance is ~0, so the model treats the rows as independent. ' ...
        'That is fine here (one row per mouse per condition) but means the mice do not ' ...
        'differ beyond the condition effects.\n']);
end

% 2) primary comparison: WT vs PS19 in vehicle
w = T.medianRho(T.group == "WT");
p = T.medianRho(T.group == "PS19");
fprintf('\n--- Primary comparison: WT vs PS19, vehicle only (one value per mouse) ---\n');
fprintf('WT   n = %d mice, %.4f +/- %.4f (mean +/- SEM)\n', numel(w), mean(w), sem(w));
fprintf('PS19 n = %d mice, %.4f +/- %.4f\n', numel(p), mean(p), sem(p));
veh = struct();
if numel(w) >= 2 && numel(p) >= 2
    [~, pT, ~, st] = ttest2(w, p, 'Vartype', 'unequal');
    pMW = ranksum(w, p);
    fprintf('Welch t(%.2f) = %.3f, P = %.4g;  Mann-Whitney P = %.4g\n', st.df, st.tstat, pT, pMW);
    veh = struct('n_WT', numel(w), 'n_PS19', numel(p), 'welch_t', st.tstat, 'welch_df', st.df, ...
        'welch_p', pT, 'mannwhitney_p', pMW);
else
    fprintf('Too few mice for a test.\n');
end

% 3) treatment within each genotype (paired where possible)
trt = struct();
for g = ["WT", "PS19"]
    a = T(T.genotype == g & ~T.lev, :);
    b = T(T.genotype == g &  T.lev, :);
    [both, ia, ib] = intersect(a.mouse, b.mouse, 'stable');
    fprintf('\n--- %s: vehicle vs LEV ---\n', g);
    fprintf('veh n = %d, LEV n = %d, same mouse in both: %d\n', height(a), height(b), numel(both));
    s = struct('n_veh', height(a), 'n_lev', height(b), 'n_paired', numel(both));
    if numel(both) >= 3
        x = a.medianRho(ia); y = b.medianRho(ib);
        [~, pT, ~, st] = ttest(x, y);
        pSR = signrank(x, y);
        fprintf('Paired on %d mice: mean change %+.4f, t(%d) = %.3f, P = %.4g; signed rank P = %.4g\n', ...
            numel(both), mean(y - x), st.df, st.tstat, pT, pSR);
        s.paired_t = st.tstat; s.paired_df = st.df; s.paired_p = pT; s.signrank_p = pSR;
    elseif height(a) >= 2 && height(b) >= 2
        [~, pT, ~, st] = ttest2(a.medianRho, b.medianRho, 'Vartype', 'unequal');
        pMW = ranksum(a.medianRho, b.medianRho);
        fprintf('Not enough paired mice; unpaired Welch t(%.2f) = %.3f, P = %.4g; Mann-Whitney P = %.4g\n', ...
            st.df, st.tstat, pT, pMW);
        s.welch_t = st.tstat; s.welch_df = st.df; s.welch_p = pT; s.mannwhitney_p = pMW;
    else
        fprintf('Too few mice for a test.\n');
    end
    trt.(g) = s;
end

out = struct('table', T, 'lme', lme, 'anova', A, 'vehicle', veh, 'treatment', trt);
end

function s = sem(v)
s = std(v) / sqrt(numel(v));
end
