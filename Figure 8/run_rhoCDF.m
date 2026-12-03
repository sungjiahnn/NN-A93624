%% run_rhoCDF.m
% Find every matlab.mat in the subfolders of a selected parent folder
% read genotype / lev / mouse ID from the folder name, and run rhoCDFpipeline
% with FOVs nested within mice.

clearvars  

signal = 'binary';   % 'binary'  : calciumdx events, 0/1
                     % 'dff'     : calciumdx dF/F (nt)
                     % 'runwin'  : activity (0/1) detected from running-window dF/F
                     % 'runwinF' : running-window dF/F .* activity (original runningwindow_Aug31.m method)

% Find sessions
root = uigetdir(pwd, 'Select the parent folder');   % folder picker
if isequal(root, 0)
    error('Folder selection was cancelled.');
end
fprintf('Selected folder: %s\n', root);

meta = parseSessionFolders(root);                   % one row per matlab.mat
fprintf('Found %d matlab.mat files\n', height(meta));
disp(meta(:, {'folder','date','mouse','genotype','lev','group'}))   

% Analysis
R = rhoCDFpipeline(meta.file, meta.group, 'Mouse', meta.mouse, ...
    'GroupOrder', {'WT','WT_lev','PS19','PS19_lev'}, 'Signal', signal);
title(signal, 'Interpreter', 'none');

disp(R.unitTable)                   % number of FOVs and median rho per mouse

% 2x2 (genotype x lev) stats: FOV-level data, mouse as random effect
T = R.table;
T.genotype = categorical(meta.genotype, {'WT','PS19'});
T.lev      = categorical(meta.lev, [false true], {'veh','lev'});
T.mouse    = categorical(T.mouse);
T = T(~isnan(T.medianRho), :);

lme = fitlme(T, 'medianRho ~ genotype*lev + (1|mouse)');
disp(anova(lme, 'DFMethod', 'satterthwaite'))   % p for genotype, lev, genotype:lev 

% Post hoc between the 4 groups
grps = {'WT','WT_lev','PS19','PS19_lev'};
pairLME = lmePairwise(T, 'medianRho', '(1|mouse)', grps, 'median rho (FOV level)');
tukey   = tukeyMouse(R.unitTable, 'medianRho', grps, 'median rho (mouse means)');

% Save
writetable(meta(:, {'folder','date','mouse','genotype','lev','group'}), fullfile(root, 'rho_meta.csv'));
writetable(R.table,     fullfile(root, ['rho_perFOV_' signal '.csv']));
writetable(R.unitTable, fullfile(root, ['rho_perMouse_' signal '.csv']));
save(fullfile(root, ['rhoCDF_results_' signal '.mat']), 'R', 'meta', 'lme', 'pairLME', 'tukey');
