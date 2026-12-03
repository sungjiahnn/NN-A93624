%% run_ensembleStates.m
% Significant ensemble activity by behavior state, for every session under a parent folder.
%
% Input per session folder: matlab.mat (calciumdx) and behaviorcategory.mat (behaviorevents.m).
%
% Six states: trueRest, spontaneousWhisking, transientRest, motionNoPuff, airpuff, airpuffMotion
% (same definitions as ensembleByBehavior.m; every significant FRAME is counted with its
%  own behavior label, frames are not grouped into events)
%
% Two measures:
%   how often   % of that state's imaging frames that are a significant ensemble
%               -> one value per session
%   how large   ensemble value (% of cells active) of each significant frame
%               -> one value per FRAME, pooled across sessions
%
% Groups: genotype (WT, PS19) x treatment (veh, lev) = 4 groups.
% Statistics, from an LME with mouse (and session, for frame-level data) as random effects:
%   omnibus  genotype x treatment marginal tests, Satterthwaite df
%   pairwise contrasts between the four groups, Satterthwaite df, Holm-corrected
%
% Figures: one summary figure per measure (one panel per state, dots = mice).
%
% Needs parseSessionFolders.m, ensembleStateSession.m, lmePairwise.m

clearvars  

%% Settings
opt.pctl          = 99.9;    % ensemble threshold: percentile of the shuffle distribution
opt.nShuffle      = 1000;
opt.seed          = 1;       % for reproducible shuffles
opt.excludeSilent = true;    % exclude cells with no transients 
opt.trueRestSec   = 3;       % rest longer than this = true rest; shorter = transient rest
opt.minFrac       = 0.5;     % an imaging frame needs this fraction of one behavior to be labeled
stateOrder = {'trueRest','spontaneousWhisking','transientRest','motionNoPuff','airpuff','airpuffMotion'};
groupOrder = {'WT','WT_lev','PS19','PS19_lev'};

% Find sessions
root = uigetdir(pwd, 'Select the parent folder');
if isequal(root, 0), error('Folder selection was cancelled.'); end
meta = parseSessionFolders(root);
disp(meta(:, {'folder','mouse','genotype','lev','group'}))

% Per-session calculation
ST = table(); SF = table(); SS = table();
for i = 1:height(meta)
    if ~isfile(fullfile(meta.folderPath{i}, 'behaviorcategory.mat'))
        warning('%s : no behaviorcategory.mat (run behaviorevents.m first), skipping', meta.folder{i});
        continue
    end
    fprintf('[%d/%d] %s\n', i, height(meta), meta.folder{i});
    [st, fr, ss] = ensembleStateSession(meta.file{i}, opt);

    ST = [ST; addLabels(st, meta(i, :))]; 
    if ~isempty(fr), SF = [SF; addLabels(fr, meta(i, :))]; end 
    SS = [SS; table(meta.folder(i), meta.mouse(i), meta.genotype(i), meta.lev(i), meta.group(i), ...
        ss.nCells, ss.threshold, nnz(ss.sig), ss.nSigUnlabeled, ss.durImg, ss.durBeh, ...
        100 * mean(ss.frameCode == 0), ...
        'VariableNames', {'session','mouse','genotype','lev','group','nCells','threshold_pct', ...
        'nSigFrames','nSigUnlabeled','durImg_s','durBeh_s','pctFramesUnlabeled'})];
end
if isempty(ST), error('No session had behaviorcategory.mat.'); end
disp(SS)

grps   = groupOrder(ismember(groupOrder, unique(ST.group)));
states = stateOrder(ismember(stateOrder, unique(ST.state)));
cols   = lines(numel(grps));


% Figure 1 + stats: how often a state is in a significant ensemble (session level)
R = struct();
figure('Color', 'w', 'Position', [40 420 300 * numel(states) 380]);
for si = 1:numel(states)
    D = ST(ST.state == states{si} & ~isnan(ST.pctFramesSignificant), :);
    M = groupsummary(D, {'group','mouse'}, 'mean', 'pctFramesSignificant');
    subplot(1, numel(states), si);
    groupScatter(M, 'mean_pctFramesSignificant', grps, cols);
    if si == 1, ylabel('% of frames in a significant ensemble'); end
    title(states{si}, 'Interpreter', 'none');

    fprintf('\n===== %s : %% frames significant =====\n', states{si});
    fprintf('%d sessions with this state, %d mice\n', height(D), numel(unique(D.mouse)));
    f = matlab.lang.makeValidName([states{si} '_pctSig']);
    R.(f).perMouse = M;
    R.(f).stats = stateStats(D, 'pctFramesSignificant', '(1|mouseC)', grps, states{si});
    writetable(M, fullfile(root, sprintf('stateEnsemble_perMouse_%s_pctSig.csv', states{si})));
end
sgtitle('Significant ensemble frames (dots = mice, mean \pm SEM)');

% Figure 2 + stats: how large the ensembles are (frame level, pooled over sessions)
figure('Color', 'w', 'Position', [40 40 300 * numel(states) 380]);
for si = 1:numel(states)
    D = SF(SF.state == states{si}, :);
    M = groupsummary(D, {'group','mouse'}, 'mean', 'ensemblePct');
    subplot(1, numel(states), si);
    groupScatter(M, 'mean_ensemblePct', grps, cols);
    if si == 1, ylabel('% cells active (significant frames)'); end
    title(states{si}, 'Interpreter', 'none');

    fprintf('\n===== %s : ensemble %% cells =====\n', states{si});
    fprintf('%d significant frames, %d sessions, %d mice\n', height(D), ...
        numel(unique(D.session)), numel(unique(D.mouse)));
    f = matlab.lang.makeValidName([states{si} '_ensemblePct']);
    R.(f).perMouse = M;
    R.(f).stats = stateStats(D, 'ensemblePct', '(1|mouseC) + (1|sessionC)', grps, states{si});
    writetable(M, fullfile(root, sprintf('stateEnsemble_perMouse_%s_ensemblePct.csv', states{si})));
end
sgtitle('Ensemble size during significant frames (dots = mice, frames pooled; mean \pm SEM)');

% Save
writetable(ST, fullfile(root, 'stateEnsemble_perSession.csv'));
writetable(SF, fullfile(root, 'stateEnsemble_perFrame.csv'));
writetable(SS, fullfile(root, 'stateEnsemble_sessionInfo.csv'));
save(fullfile(root, 'stateEnsemble_results.mat'), 'ST', 'SF', 'SS', 'R', 'meta', 'opt');
fprintf('\nSaved to: %s\n', root);

%% ---------------------------------------------------------------------
function T = addLabels(T, m)
n = height(T);
T.session  = repmat(m.folder,   n, 1);
T.mouse    = repmat(m.mouse,    n, 1);
T.genotype = repmat(m.genotype, n, 1);
T.lev      = repmat(m.lev,      n, 1);
T.group    = repmat(m.group,    n, 1);
T.state    = string(T.state);
end

function groupScatter(M, var, grps, cols)
hold on
for g = 1:numel(grps)
    y = M.(var)(strcmp(M.group, grps{g}));
    y = y(~isnan(y));
    if isempty(y), continue; end
    scatter(g + 0.06 * randn(size(y)), y, 40, cols(g,:), 'filled', 'MarkerFaceAlpha', 0.6);
    errorbar(g, mean(y), std(y) / sqrt(numel(y)), 'k', 'LineWidth', 1.5, 'CapSize', 10);
    plot(g + [-0.2 0.2], mean(y) * [1 1], 'k', 'LineWidth', 2);
    text(g, 0, sprintf('n=%d', numel(y)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end
xticks(1:numel(grps)); xticklabels(grps); set(gca, 'TickLabelInterpreter', 'none');
xlim([0.5 numel(grps) + 0.5]); ylim([0 inf]); box off
end

function out = stateStats(D, var, randomPart, grps, label)
% Skipped when there are too few mice for the random-effect variance to be estimated;
% group means are printed instead.
out = struct('omnibus', table(), 'pairwise', table());
D = D(~isnan(D.(var)), :);
nMice = numel(unique(D.mouse));
nGroupsPresent = nnz(arrayfun(@(g) nnz(strcmp(D.group, grps{g})) > 0, 1:numel(grps)));
if nMice < 4 || height(D) < 8 || nGroupsPresent < 2
    fprintf('Not enough data for a model (%d mice, %d values) - group means only:\n', nMice, height(D));
    disp(groupsummary(D, 'group', {'mean','std'}, var))
    return
end
D.genotypeC = categorical(D.genotype, {'WT','PS19'});
D.levC      = categorical(D.lev, [false true], {'veh','lev'});
D.mouseC    = categorical(D.mouse);
D.sessionC  = categorical(D.session);

lme = fitlme(D, sprintf('%s ~ genotypeC*levC + %s', var, randomPart), 'DummyVarCoding', 'effects');
out.omnibus = anova(lme, 'DFMethod', 'satterthwaite');
fprintf('--- %s: LME genotype x treatment, Satterthwaite df ---\n', label);
disp(out.omnibus)
out.lme = lme;

out.pairwise = lmePairwise(D, var, randomPart, grps, label);
if ~isempty(out.pairwise) && (any(~isfinite(out.pairwise.p_raw)) || any(out.pairwise.F > 1e6))
    warning('%s: the model did not fit properly - do not use these p values.', label);
end
end
