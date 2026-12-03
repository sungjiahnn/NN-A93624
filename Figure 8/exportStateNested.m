function exportStateNested(perEventCsv)
% exportStateNested  Ensemble values per mouse, laid out for a Prism Nested table.
% Input: stateEnsemble_perFrame.csv from run_ensembleStates.m
%        (one row per significant ensemble frame: state, ensemblePct, mouse, group, ...)
%
% Output, in the same folder, two layouts of the SAME raw per-frame ensemble values:
%
%   stateViolin_<state>_ensemblePct.csv   (for violin / column plots)
%     one column per group (WT, WT_lev, PS19, PS19_lev), one row per significant frame
%     -> paste into a Prism Column table and plot as violins
%
%   stateNested_<state>_ensemblePct.csv   (for nested plots / nested tests)
%     one column per mouse, named <group>_<mouse>, one row per significant frame
%     -> paste into a Prism Nested table: each group is one column with its mice as
%        subcolumns, and the frames are the replicate values inside each subcolumn
%   stateNested_counts.csv
%     significant frames per mouse and state to check the column lengths in Prism
%
% Mice are ordered WT, WT_lev, PS19, PS19_lev; empty cells are left blank.

groupOrder = {'WT','WT_lev','PS19','PS19_lev'};

if nargin < 1 || isempty(perEventCsv)
    [f, pth] = uigetfile('stateEnsemble_perFrame.csv', 'Select stateEnsemble_perFrame.csv');
    if isequal(f, 0), return; end
    perEventCsv = fullfile(pth, f);
end
[outDir, ~] = fileparts(perEventCsv);
E = readtable(perEventCsv, 'TextType', 'string');
E.group = string(E.group); E.mouse = string(E.mouse); E.state = string(E.state);

% column order: group order first, then mouse name
[mg, gName, mName] = findgroups(E.group, E.mouse); 
[~, gi] = ismember(gName, groupOrder);
gi(gi == 0) = numel(groupOrder) + 1;              
[~, ord] = sortrows([gi, double(categorical(mName, unique(mName)))]);
gName = gName(ord); mName = mName(ord);
colNames = matlab.lang.makeValidName(gName + "_" + mName);

states = unique(E.state, 'stable');
grpsPresent = groupOrder(ismember(groupOrder, unique(E.group)));
counts = table();
for s = 1:numel(states)
    Es = E(E.state == states(s), :);

    % column table: one column per group, every event as a row (violin plots)
    gv = cellfun(@(g) Es.ensemblePct(Es.group == g), grpsPresent, 'UniformOutput', false);
    nRowG = max(cellfun(@numel, gv));
    outG = cell(nRowG + 1, numel(grpsPresent)); outG(:) = {''};
    outG(1, :) = grpsPresent;
    for k = 1:numel(grpsPresent)
        outG(1 + (1:numel(gv{k})), k) = num2cell(gv{k});
    end
    writecell(outG, fullfile(outDir, sprintf('stateViolin_%s_ensemblePct.csv', states(s))));

    vals = cell(1, numel(colNames));
    for k = 1:numel(colNames)
        vals{k} = Es.ensemblePct(Es.group == gName(k) & Es.mouse == mName(k));
    end
    nRow = max(cellfun(@numel, vals));
    out = cell(nRow + 1, numel(colNames)); out(:) = {''};
    out(1, :) = cellstr(colNames)';
    for k = 1:numel(colNames)
        out(1 + (1:numel(vals{k})), k) = num2cell(vals{k});
    end
    fn = fullfile(outDir, sprintf('stateNested_%s_ensemblePct.csv', states(s)));
    writecell(out, fn);
    fprintf('%-22s %4d frames, %2d mice with data (%s)\n', states(s), height(Es), ...
        nnz(cellfun(@numel, vals) > 0), strjoin(compose('%s %d', string(grpsPresent)', ...
        cellfun(@numel, gv)'), ', '));
    counts = [counts; table(repmat(states(s), numel(colNames), 1), gName, mName, ...
        cellfun(@numel, vals)', 'VariableNames', {'state','group','mouse','nSigFrames'})]; 
end
writetable(counts, fullfile(outDir, 'stateNested_counts.csv'));
fprintf('Saved stateNested_counts.csv\n');
end
