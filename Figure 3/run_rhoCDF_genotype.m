%% run_rhoCDF_genotype.m
% Pairwise Spearman rho between cells and cumulative distribution, WT vs PS19
%
% For each session (matlab.mat): Spearman rho for every pair of active cells,
% median rho of the session, and the resampled cumulative distribution.
% Sessions from the same mouse are averaged, so the plot (mean +/- SE) and the
% mouse-level tests use one value per mouse.
%
% Statistics on the session median rho (not on the individual pairs, which are
% not independent):
%   1) LME (REML): medianRho ~ genotype + (1|mouse), Satterthwaite df  (sessions nested in mice)
%   2) mouse means: Welch's t-test and Mann-Whitney (one value per mouse)
%
% Folder names: date_mouseID_genotype_etc (read by parseSessionFolders.m).
% Needs: parseSessionFolders.m, rhoCDFpipeline.m (and runningWindowActivity.m for runwin signals)

clearvars

signal = 'binary';   % 'binary' (calciumdx events 0/1), 'dff', 'runwin', 'runwinF'

% Find sessions
root = uigetdir(pwd, 'Select the parent folder');
if isequal(root, 0), return; end
meta = parseSessionFolders(root);                  % one row per matlab.mat (first-level subfolders)
fprintf('Found %d sessions\n', height(meta));
disp(meta(:, {'folder','date','mouse','genotype'}))   % <-- check mouse / genotype
if any(~ismember(meta.genotype, {'WT','PS19'}))
    error('Genotype not found for some folders (see the warnings above).');
end

% Rho + cumulative distribution (sessions averaged within each mouse)
R = rhoCDFpipeline(meta.file, meta.genotype, 'Mouse', meta.mouse, ...
    'GroupOrder', {'WT','PS19'}, 'Signal', signal);
title(sprintf('Pairwise Spearman \\rho (%s)', signal), 'Interpreter', 'tex');
disp(R.unitTable)

% 1) LME on session median rho, mouse as random effect (REML, Satterthwaite)
T = R.table;
T.genotype = categorical(meta.genotype, {'WT','PS19'});
T.mouse    = categorical(T.mouse);
T = T(~isnan(T.medianRho), :);
lme = fitlme(T, 'medianRho ~ genotype + (1|mouse)', 'FitMethod', 'REML');
A = anova(lme, 'DFMethod', 'satterthwaite');
fprintf('\n--- LME (REML): medianRho ~ genotype + (1|mouse), Satterthwaite df ---\n');
disp(A)
gRow = strcmp(A.Term, 'genotype');
fprintf('genotype: F(%d, %.2f) = %.3f, P = %.4g\n', A.DF1(gRow), A.DF2(gRow), A.FStat(gRow), A.pValue(gRow));

% 2) mouse means (one value per mouse)
U = R.unitTable;
w = U.medianRho(strcmp(U.group, 'WT'));
p = U.medianRho(strcmp(U.group, 'PS19'));
[~, pT, ~, st] = ttest2(w, p, 'Vartype', 'unequal');
pMW = ranksum(w, p);
fprintf('\n--- Mouse means ---\n');
fprintf('WT   n = %d mice, median rho = %.3f +/- %.3f (mean +/- SEM)\n', numel(w), mean(w), std(w)/sqrt(numel(w)));
fprintf('PS19 n = %d mice, median rho = %.3f +/- %.3f (mean +/- SEM)\n', numel(p), mean(p), std(p)/sqrt(numel(p)));
fprintf('Welch t(%.2f) = %.3f, P = %.4g;  Mann-Whitney P = %.4g\n', st.df, st.tstat, pT, pMW);

% Save
S = table(["LME (REML, Satterthwaite), session median rho"; "Welch t-test, mouse means"; "Mann-Whitney, mouse means"], ...
    [A.FStat(gRow); st.tstat; NaN], [A.DF2(gRow); st.df; NaN], [A.pValue(gRow); pT; pMW], ...
    'VariableNames', {'test','statistic','df','p'});
disp(S)
writetable(meta(:, {'folder','date','mouse','genotype'}), fullfile(root, 'rho_meta.csv'));
writetable(R.table,     fullfile(root, ['rho_perSession_' signal '.csv']));
writetable(R.unitTable, fullfile(root, ['rho_perMouse_' signal '.csv']));
writetable(S,           fullfile(root, ['rho_stats_' signal '.csv']));
save(fullfile(root, ['rhoCDF_genotype_' signal '.mat']), 'R', 'meta', 'lme', 'S');
fprintf('Saved results in %s\n', root);
