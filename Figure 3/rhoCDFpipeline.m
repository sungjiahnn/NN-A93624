function R = rhoCDFpipeline(files, groups, varargin)
% rhoCDFpipeline  From CalciumDX results (matlab.mat files), compute in one pass:
%   pairwise cell correlations -> resampled cumulative fraction curves
%   -> group mean ± SE plot -> stats.
%
% Options (Name,Value):
%   'Signal'    : 'binary'  (0/1 built from calciumdx onsets/offsets, default)
%                 'dff'     (calciumdx nt)
%                 'runwin'  (activity 0/1 detected from running-window dF/F)
%                 'runwinF' (running-window dF/F .* activity, original runningwindow_Aug31.m method)
%   'RunWinOpts': parameters for the runwin signals, e.g. {'WindowSec',30,'OnsetSD',2}
%                 (see runningWindowActivity.m)
%   'Type'      : 'Spearman' (default) | 'Pearson'
%   'MinEvents' : (binary/dff) exclude cells with fewer calciumdx events than this (default 1)
%                 For runwin signals, cells with no detected activity are excluded (as in the original)
%   'Grid'      : cumulative fraction points to resample at (default 0:0.001:1)
%   'Plot'      : true (default) | false
%   'Mouse'     : mouse ID for each file (same length as files). If given, FOVs from the
%                 same mouse (and group) are averaged first, and mean ± SEM / stats are
%                 computed at the mouse level (nesting). If omitted, each file is one unit.
%   'GroupOrder': display order of groups, e.g. {'WT','WT_lev','PS19','PS19_lev'}
%
% Output R:
%   R.Q         : (files x Grid) quantile curve of each file (= x values of the resampled CDF)
%   R.table     : per file: number of cells, number of pairs, median / mean rho
%   R.allRho    : per file: vector of all pairwise rho values
%   R.unitTable : per mouse (unit): number of FOVs, mean of FOV median rho
%   R.stats     : group comparison (mouse-level median rho; FOV-level LME if 'Mouse' is given)

ip = inputParser;
addParameter(ip,'Signal','binary');
addParameter(ip,'Type','Spearman');
addParameter(ip,'MinEvents',1);
addParameter(ip,'Grid',0:0.001:1);
addParameter(ip,'Plot',true);
addParameter(ip,'Mouse',[]);
addParameter(ip,'GroupOrder',[]);
addParameter(ip,'RunWinOpts',{});
parse(ip,varargin{:});
opt = ip.Results;

files  = cellstr(files(:));
groups = cellstr(string(groups(:)));
nF = numel(files);
assert(numel(groups)==nF, 'files and groups must have the same length.');
hasMouse = ~isempty(opt.Mouse);
if hasMouse
    mouse = cellstr(string(opt.Mouse(:)));
    assert(numel(mouse)==nF, 'Mouse and files must have the same length.');
else
    mouse = files;                    % each file is an independent unit
end

grid   = opt.Grid(:)';
Q      = nan(nF, numel(grid));
allRho = cell(nF,1);
nCells = nan(nF,1); nPairs = nan(nF,1);
medRho = nan(nF,1); meanRho = nan(nF,1);

for f = 1:nF
    S = load(files{f}, 'region');
    ncells = numel(S.region.contours);
    len    = size(S.region.traces, 2);
    sig    = lower(opt.Signal);

    switch sig
        case {'binary','dff'}
            % based on calciumdx events (region onsets/offsets)
            B = zeros(ncells, len);
            for c = 1:ncells
                on = S.region.onsets{c}; off = S.region.offsets{c};
                for d = 1:numel(on)
                    B(c, on(d):off(d)) = 1;   % 1 from onset to offset
                end
            end
            if strcmp(sig, 'binary')
                X = B;
            else
                T = load(files{f}, 'nt'); X = T.nt;   % nt is only needed for 'dff'
            end
            nEv  = cellfun(@numel, S.region.onsets(:));
            keep = nEv >= opt.MinEvents;

        case {'runwin','runwinf'}
            % running-window dF/F + own activity detection (runningwindow_Aug31.m method)
            vars = who('-file', files{f});
            if ismember('tr', vars)                  % use the saved tr if the file has one
                T = load(files{f}, 'tr'); tr = T.tr;
            else
                tr = S.region.traces;
            end
            [act, ~, actF] = runningWindowActivity(tr, S.region.timeres, opt.RunWinOpts{:});
            if strcmp(sig, 'runwin'), X = act; else, X = actF; end
            keep = any(act, 2);                      % drop cells with no detected activity

        otherwise
            error('Signal must be ''binary'' | ''dff'' | ''runwin'' | ''runwinF''');
    end

    keep = keep(:) & std(X,0,2) > 0;                 % drop constant traces (rho undefined)
    X = X(keep,:);
    if size(X,1) < 2
        warning('%s: fewer than 2 cells left, skipping.', files{f});
        continue
    end

    % pairwise correlation (lower triangle, diagonal excluded)
    r = corr(X', 'type', opt.Type);
    v = r(tril(true(size(r)), -1));
    v = v(~isnan(v));

    allRho{f}  = v;
    nCells(f)  = size(X,1);
    nPairs(f)  = numel(v);
    medRho(f)  = median(v);
    meanRho(f) = mean(v);
    Q(f,:)     = quantile(v, grid);   % rho value at each cumulative fraction p 
end

R.Q = Q; R.grid = grid; R.allRho = allRho; R.files = files; R.groups = groups;
R.table = table(files, groups, mouse, nCells, nPairs, medRho, meanRho, ...
    'VariableNames', {'file','group','mouse','nCells','nPairs','medianRho','meanRho'});

% nest by mouse (+group): average the FOV curves of each mouse first
ok   = find(~isnan(medRho));
key  = strcat(groups(ok), '|', mouse(ok));
[~, first, uidx] = unique(key, 'stable');
nU = numel(first);
unitQ = nan(nU, numel(grid)); unitMed = nan(nU,1); unitN = nan(nU,1);
for u = 1:nU
    rows = ok(uidx==u);
    unitQ(u,:) = mean(Q(rows,:), 1);
    unitMed(u) = mean(medRho(rows));
    unitN(u)   = numel(rows);
end
unitGroup = groups(ok(first)); unitMouse = mouse(ok(first));
R.unitQ = unitQ;
R.unitTable = table(unitGroup, unitMouse, unitN, unitMed, ...
    'VariableNames', {'group','mouse','nFOV','medianRho'});

% group order
cats = unique(unitGroup, 'stable');
if ~isempty(opt.GroupOrder)
    ord  = cellstr(string(opt.GroupOrder(:)));
    cats = [ord(ismember(ord, cats)); cats(~ismember(cats, ord))];
end
nG = numel(cats);

% group mean ± SE (unit = mouse)
R.groupMean = nan(nG, numel(grid)); R.groupSEM = nan(nG, numel(grid)); R.groupN = zeros(nG,1);
for g = 1:nG
    Qg = unitQ(strcmp(unitGroup, cats{g}), :);
    R.groupN(g)      = size(Qg,1);
    R.groupMean(g,:) = mean(Qg, 1);
    R.groupSEM(g,:)  = std(Qg, 0, 1) ./ sqrt(size(Qg,1));
end
R.groupNames = cats;
unitName = 'files'; if hasMouse, unitName = 'mice'; end
for g = 1:nG
    fprintf('%-10s n = %d %s, median rho = %.3f ± %.3f (SEM)\n', cats{g}, R.groupN(g), unitName, ...
        mean(unitMed(strcmp(unitGroup,cats{g}))), ...
        std(unitMed(strcmp(unitGroup,cats{g})))/sqrt(R.groupN(g)));
end

% stats 1: compare median rho per unit (mouse)
if nG == 2
    a = unitMed(strcmp(unitGroup, cats{1})); b = unitMed(strcmp(unitGroup, cats{2}));
    R.stats.ranksum_p = ranksum(a, b);
    [~, R.stats.ttest2_p] = ttest2(a, b);
    fprintf('Mann-Whitney p = %.4g, t-test p = %.4g\n', R.stats.ranksum_p, R.stats.ttest2_p);
elseif nG > 2
    R.stats.kruskalwallis_p = kruskalwallis(unitMed, unitGroup, 'off');
    R.stats.anova1_p        = anova1(unitMed, unitGroup, 'off');
    fprintf('Kruskal-Wallis p = %.4g, one-way ANOVA p = %.4g\n', ...
        R.stats.kruskalwallis_p, R.stats.anova1_p);
end

% stats 2: FOV-level data with mouse as random effect (works with unequal FOVs per mouse)
if hasMouse && nG >= 2
    T = R.table(ok,:);
    T.group = categorical(T.group, cats);
    T.mouse = categorical(T.mouse);
    R.stats.lme = fitlme(T, 'medianRho ~ group + (1|mouse)');
    a1 = anova(R.stats.lme, 'DFMethod', 'satterthwaite');
    R.stats.lme_group_p = a1.pValue(strcmp(a1.Term,'group'));
    fprintf('LME (medianRho ~ group + (1|mouse)): group p = %.4g\n', R.stats.lme_group_p);
end

% plot: x = rho, y = cumulative fraction, SE shaded horizontally
if opt.Plot
    figure('Color','w'); hold on
    cols = lines(nG); h = gobjects(nG,1);
    for g = 1:nG
        m = R.groupMean(g,:); s = R.groupSEM(g,:);
        fill([m-s, fliplr(m+s)], [grid, fliplr(grid)], cols(g,:), ...
            'FaceAlpha', 0.2, 'EdgeColor', 'none');
        h(g) = plot(m, grid, 'Color', cols(g,:), 'LineWidth', 1.5);
    end
    lg = strcat(cats, ' (n=', cellstr(string(R.groupN)), ')');
    legend(h, lg, 'Location', 'southeast', 'Interpreter', 'none'); legend boxoff
    xlabel(sprintf('%s \\rho (%s)', opt.Type, opt.Signal));
    ylabel('Cumulative fraction');
    ylim([0 1]); box off; hold off
end
end
