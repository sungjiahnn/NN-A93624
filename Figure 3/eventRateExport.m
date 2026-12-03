%% eventRateExport.m
% Calcium event rate per cell (CalciumDX onsets), WT vs PS19, exported for Prism.
%
% For every session folder under a parent folder (date_mouseID_genotype_etc):
%   events per cell = number of CalciumDX onsets (region.onsets)
%   rate            = events / recording length, in events per minute
% Cells from all sessions of the same mouse go into that mouse's column.
%
% Output (parent folder):
%   eventRate_forPrism_nested.csv : one column per mouse (WT_<id> ..., PS19_<id> ...),
%                                   one row per cell -> paste into a Prism Nested table
%                                   (A = WT mice, B = PS19 mice) -> nested t-test
%   eventRate_perMouse.csv        : mouse, genotype, n sessions, n cells, mean / median rate
%   eventRate_perCell.csv         : every cell with session, mouse, genotype, events, rate
% Needs parseSessionFolders.m

clearvars

% Settings
activeOnly = true;    % true = only cells with >= 1 event (same cells as the ensemble analysis)

% Sessions
root = uigetdir(pwd, 'Select the parent folder (one subfolder per session)');
if isequal(root, 0), return; end
meta = parseSessionFolders(root);
disp(meta(:, {'folder','mouse','genotype'}))

% Events per cell
C = table();
for k = 1:height(meta)
    S = load(meta.file{k}, 'region'); r = S.region;
    durMin  = size(r.traces, 2) * r.timeres / 60;
    nEv     = cellfun(@numel, r.onsets(:));
    if activeOnly, nEv = nEv(nEv > 0); end
    n = numel(nEv);
    C = [C; table(repmat(string(meta.folder{k}), n, 1), repmat(string(meta.mouse{k}), n, 1), ...
        repmat(string(meta.genotype{k}), n, 1), nEv, nEv / durMin, ...
        'VariableNames', {'session','mouse','genotype','nEvents','eventsPerMin'})]; %#ok<AGROW>
end

% Per mouse
[g, mouse, geno] = findgroups(C.mouse, C.genotype);
M = table(mouse, geno, splitapply(@(s) numel(unique(s)), C.session, g), ...
    splitapply(@numel, C.eventsPerMin, g), splitapply(@mean, C.eventsPerMin, g), ...
    splitapply(@median, C.eventsPerMin, g), ...
    'VariableNames', {'mouse','genotype','nSessions','nCells','meanRate','medianRate'});
M = sortrows(M, {'genotype','mouse'}, {'descend','ascend'});      % WT first
disp(M)

for gname = ["WT","PS19"]
    x = M.meanRate(M.genotype == gname);
    fprintf('%-4s: %d mice, %.2f +/- %.2f events/min (mean +/- SEM of mouse means)\n', ...
        gname, numel(x), mean(x), std(x) / sqrt(numel(x)));
end

% Prism nested layout: one column per mouse, cells as rows
names = M.genotype + "_" + M.mouse;
nMax  = max(M.nCells);
out   = cell(nMax + 1, height(M));
out(1, :) = cellstr(names');
out(2:end, :) = {''};
for j = 1:height(M)
    v = C.eventsPerMin(C.mouse == M.mouse(j) & C.genotype == M.genotype(j));
    out(1 + (1:numel(v)), j) = num2cell(v);
end
writecell(out, fullfile(root, 'eventRate_forPrism_nested.csv'));
writetable(M, fullfile(root, 'eventRate_perMouse.csv'));
writetable(C, fullfile(root, 'eventRate_perCell.csv'));
fprintf('Saved eventRate_*.csv in %s\n', root);
