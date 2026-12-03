%% linescanTraceMouseMean.m
% Line-scan traces (raw speed, or % change): mean +/- SE across mice, WT vs PS19,
% all segments in one plot.
%
% Input : first tab of the line-scan Excel file (one row per trial):
%         mouseid, phenotype, segment, geomean (baseline diameter), column K (notes),
%         and the trace columns with numeric headers 0.1, 0.2, ... 20 (time in s).
% Steps :
%   1) each trial -> raw trace values (plotRaw = true), or % change =
%      (trace / geomean - 1) * 100 (plotRaw = false; same baseline as the 'percent' column)
%   2) mean of all trials of the same mouse and segment  -> one trace per mouse
%   3) mean +/- SE across mice, per genotype and segment


clearvars

%% Settings
segments       = ["PA","1st","2nd"];   % line styles: solid, dashed, dotted
plotRaw        = true;                 % true = raw speed; false = % change from baseline
rawLabel       = 'RBC speed (mm/s)';   % y-axis label for raw values (check the unit)
excludeFlagged = true;                 % skip rows with a note in column K
flagColumn     = 11;                   % column K
stimOn         = 5;                    % air-puff onset (s)
stimDur        = 5;                    % air-puff duration (s)
cols = struct('WT', [0 0.45 0.85], 'PS19', [0.85 0.2 0.2]);

% Read first tab
[f, d] = uigetfile({'*.xlsx;*.xls', 'Excel files'}, 'Select the line-scan Excel file');
if isequal(f, 0), return; end
C = readcell(fullfile(d, f), 'Sheet', 1);
hdrRaw = C(1, :);
hdr = lower(textCol(hdrRaw));
D = C(2:end, :);

mouse     = textCol(D(:, findColumn(hdr, 'mouseid')));
phenotype = textCol(D(:, findColumn(hdr, 'phenotype')));
segment   = textCol(D(:, findColumn(hdr, 'segment')));
base      = cellfun(@cellNumber, D(:, findColumn(hdr, 'geomean')));

% trace columns = columns whose header is a number (time in s)
isTime = cellfun(@(h) isnumeric(h) && isscalar(h) && ~isnan(h), hdrRaw);
t      = cell2mat(hdrRaw(isTime));
trace  = cellfun(@cellNumber, D(:, isTime));            % trials x time (raw values)

%% Trials to use
use = mouse ~= "";
if ~plotRaw, use = use & ~isnan(base) & base > 0; end
if excludeFlagged
    use = use & textCol(D(:, flagColumn)) == "";
end
if plotRaw
    val = trace;                                        % raw values per trial
    yLab = rawLabel;
else
    val = (trace ./ base - 1) * 100;                    % % change per trial
    yLab = 'Change from baseline (%)';
end

%% Plot: all segments and both genotypes in one axes
% color = genotype (WT blue, PS19 red); line style = segment
styles = ["-","--",":"];                               % PA, 1st, 2nd
figure('Color','w', 'Position', [100 100 720 400]);
ax = axes; hold(ax, 'on');
yl = [inf -inf];
h = gobjects(0); lab = strings(0);
summary = table();
for s = 1:numel(segments)
    for g = ["WT","PS19"]
        rows = use & phenotype == g & segment == segments(s);
        ids  = unique(mouse(rows));
        M = nan(numel(ids), numel(t));                  % one trace per mouse
        for k = 1:numel(ids)
            M(k,:) = mean(val(rows & mouse == ids(k), :), 1, 'omitnan');
        end
        n  = size(M, 1);
        if n == 0, continue; end
        mu = mean(M, 1, 'omitnan');
        se = std(M, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(M), 1));
        fill(ax, [t fliplr(t)], [mu+se fliplr(mu-se)], cols.(g), ...
            'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        h(end+1) = plot(ax, t, mu, 'Color', cols.(g), 'LineStyle', styles(s), 'LineWidth', 1.5); 
        lab(end+1) = sprintf('%s %s (n = %d mice)', g, segments(s), n); 
        yl = [min(yl(1), min(mu-se)) max(yl(2), max(mu+se))];
        summary = [summary; table(segments(s), g, n, 'VariableNames', {'segment','genotype','nMice'})]; 
    end
end

% stimulus bar (blue) below the traces
if all(isfinite(yl))
    pad = 0.08 * diff(yl);
    plot(ax, [stimOn stimOn+stimDur], [yl(1)-pad yl(1)-pad], 'b-', 'LineWidth', 4, 'HandleVisibility', 'off');
    ylim(ax, [yl(1)-2*pad yl(2)+pad]);
end
xlim(ax, [t(1) t(end)]);
xlabel(ax, 'Time (s)'); ylabel(ax, yLab);
if ~isempty(h), legend(ax, h, lab, 'Location', 'northeastoutside', 'Box', 'off'); end
box(ax, 'off');
disp(summary)

% Export trace mean +/- SE for Source Data (mouse level, as plotted)
Tsrc = table(t(:), 'VariableNames', {'time_s'});

for s = 1:numel(segments)
    for g = ["WT","PS19"]

        rows = use & phenotype == g & segment == segments(s);
        ids  = unique(mouse(rows));

        tag = matlab.lang.makeValidName(g + "_" + segments(s));

        if isempty(ids)
            Tsrc.(tag + "_mean") = nan(numel(t), 1);
            Tsrc.(tag + "_SEM")  = nan(numel(t), 1);
            Tsrc.(tag + "_nMice")= zeros(numel(t), 1);
            continue
        end

        % one trace per mouse first, exactly as in the figure
        M = nan(numel(ids), numel(t));
        for k = 1:numel(ids)
            M(k,:) = mean(val(rows & mouse == ids(k), :), 1, 'omitnan');
        end

        nvec = sum(~isnan(M), 1)';                  % mice contributing at each time point
        mu   = mean(M, 1, 'omitnan')';
        se   = (std(M, 0, 1, 'omitnan') ./ sqrt(max(sum(~isnan(M), 1), 1)))';
        se(nvec < 2) = NaN;                         % SE undefined with fewer than 2 mice

        Tsrc.(tag + "_mean")  = mu;
        Tsrc.(tag + "_SEM")   = se;
        Tsrc.(tag + "_nMice") = nvec;
    end
end

if plotRaw
    outName = 'SourceData_linescan_traces_raw.csv';
else
    outName = 'SourceData_linescan_traces_percent.csv';
end
writetable(Tsrc, outName);
fprintf('Saved %s (%d time points, %d columns)\n', outName, height(Tsrc), width(Tsrc));

% Trials and mice behind each trace
fprintf('\n%-6s %-6s %7s %7s\n', 'geno', 'seg', 'nMice', 'nTrials');
for s = 1:numel(segments)
    for g = ["WT","PS19"]
        rows = use & phenotype == g & segment == segments(s);
        fprintf('%-6s %-6s %7d %7d\n', g, segments(s), numel(unique(mouse(rows))), nnz(rows));
    end
end


function s = textCol(X)
    s = strings(size(X));
    for k = 1:numel(X)
        c = X{k};
        if isnumeric(c) || islogical(c)
            if ~isempty(c) && ~isnan(c), s(k) = string(num2str(c)); end
        elseif ischar(c) || isstring(c)
            v = strtrim(string(c));
            if ~ismissing(v), s(k) = v; end
        end
    end
end

function x = cellNumber(c)
    if isnumeric(c) && isscalar(c), x = double(c);
    else, x = str2double(string(c));
    end
    if isempty(x) || ismissing(x), x = NaN; end
end

function k = findColumn(hdr, name)
% column index of a header name (case-insensitive)
    k = find(hdr == name, 1);
    if isempty(k)
        error('Column "%s" not found in row 1. Headers found: %s', name, strjoin(hdr(hdr ~= ""), ', '));
    end
end
