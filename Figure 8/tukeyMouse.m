function out = tukeyMouse(M, yName, groupOrder, label)
% tukeyMouse  Two-way ANOVA (genotype x lev) on per-mouse values + Tukey HSD
%   across the 4 groups (WT, WT_lev, PS19, PS19_lev).
%
%   out = tukeyMouse(M, yName, groupOrder, label)
%     M          : table with one row per mouse (per group), with a 'group' column
%                  ('WT','WT_lev','PS19','PS19_lev') and the value column yName
%     yName      : name of the value column, e.g. 'mean_sigPeakPct'
%     groupOrder : display order of groups, e.g. {'WT','WT_lev','PS19','PS19_lev'}
%     label      : text printed as a header
%   out.anova    : ANOVA table (genotype, lev, genotype:lev)
%   out.tukey    : pairwise table: group A, group B, difference (A - B), 95% CI, p (Tukey)


if nargin < 4, label = yName; end
y   = M.(yName);
grp = cellstr(string(M.group));
ok  = ~isnan(y);
y = y(ok); grp = grp(ok);

geno = repmat({'WT'}, size(grp));  geno(contains(grp, 'PS19')) = {'PS19'};
lev  = repmat({'veh'}, size(grp)); lev(contains(grp, 'lev'))   = {'lev'};

[~, tbl, stats] = anovan(y, {geno, lev}, 'model', 'interaction', ...
    'varnames', {'genotype','lev'}, 'display', 'off');
fCol = find(strcmp(tbl(1,:), 'F'));                  % column positions differ between versions
pCol = find(contains(tbl(1,:), 'Prob'));
dCol = find(contains(tbl(1,:), 'd.f.'));
rows = 2:size(tbl,1)-2;                              % genotype, lev, genotype*lev (not Error/Total)
out.anova = table(tbl(rows,1), cell2mat(tbl(rows,dCol)), cell2mat(tbl(rows,fCol)), ...
    cell2mat(tbl(rows,pCol)), 'VariableNames', {'Source','df','F','p'});
out.dfError = tbl{end-1, dCol};

% Tukey HSD over the 4 genotype x lev cells
[c, ~, ~, gnames] = multcompare(stats, 'Dimension', [1 2], 'CType', 'hsd', 'Display', 'off');
names = cellfun(@cellName, gnames, 'UniformOutput', false);
A = names(c(:,1)); B = names(c(:,2));
out.tukey = table(A, B, c(:,4), c(:,3), c(:,5), c(:,6), ...
    'VariableNames', {'groupA','groupB','diff_AminusB','CI_low','CI_high','p_Tukey'});

% sort rows to follow groupOrder
[~, ia] = ismember(out.tukey.groupA, groupOrder);
[~, ib] = ismember(out.tukey.groupB, groupOrder);
[~, ord] = sortrows([ia ib]);
out.tukey = out.tukey(ord, :);

fprintf('\n--- %s: two-way ANOVA on mouse means (n = %d mice) ---\n', label, numel(y));
disp(out.anova); fprintf('(error df = %d)\n', out.dfError);
fprintf('--- Tukey HSD ---\n');
disp(out.tukey)
end

function s = cellName(g)
% 'genotype=WT,lev=veh' -> 'WT', 'genotype=PS19,lev=lev' -> 'PS19_lev'
tok = regexp(g, 'genotype=(\w+),lev=(\w+)', 'tokens', 'once');
s = tok{1};
if strcmp(tok{2}, 'lev'), s = [s '_lev']; end
end
