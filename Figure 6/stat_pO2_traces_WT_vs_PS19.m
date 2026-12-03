function stat_pO2_traces_WT_vs_PS19()
% pO2 traces (one CSV file per mouse; first column = vessel type, then the trace)
% -> for EVERY input row (vessel trace): baseline, first peak, second peak and
%    AUC over the whole stimulation, saved to one CSV (one row per vessel trace).
% Then averages the vessels of each mouse per vessel type -> 1 value per mouse, and saves
% Prism tables for each measure:
%   column table per vessel type (columns WT, PS19; one row per mouse) -> t-test / Mann-Whitney
%   grouped table (rows = vessel types, one subcolumn per mouse)       -> two-way mixed model
%
% Frames (index into the trace; dt = 0.8638 s per frame):
%   baseline     frames 13:17   -> mean
%   stimulation  frames 18:52 18:50  -> AUC of (trace - baseline), x dt  (unit: mmHg x s)
%   first peak   frames 19:21   -> max
%   second peak  frames 41:52 42:50  -> median
% Peaks are saved raw (mmHg), baseline-subtracted (_net, mmHg) and normalized to
% baseline (_norm, ratio; 1 = baseline).

% Settings
base_range        = 13:17;
stim_range        = 18:52;
first_peak_range  = 19:21;
second_peak_range = 42:52;
dt = 0.8638;                                   % s per frame
prismMeasures = {'first_peak_norm', 'second_peak_norm', 'AUC_net'};   % measures to export
mouseStat     = 'mean';        % 'mean' or 'median' of the vessels within each mouse

% Files (one CSV per mouse; file name = mouse ID)
root = '';                      % common parent folder, or '' if entries are full paths

wtList = { ...
    'WT_M8.csv'
    'WT_M5.csv'
    'WT_M29.csv'
    'WT_M19.csv'
    'WT_M10.csv'
    'WT_6.csv'
    'WT_17.csv'
    };

psList = { ...
    'PS19_M24.csv'
    'PS19_F20.csv'
    'PS19_F19.csv'
    'PS19_30.csv'
    'PS19_23.csv'
    'PS19_22.csv'
    };

[wt_files, wt_path] = resolveCsvList(wtList, root, 'WT');
if isempty(wt_files), return; end
[ps_files, ps_path] = resolveCsvList(psList, root, 'PS19');
if isempty(ps_files), return; end

R = struct('base', base_range, 'stim', stim_range, 'first', first_peak_range, ...
    'second', second_peak_range, 'dt', dt);
T = [processGroup(wt_files, wt_path, "WT", R); processGroup(ps_files, ps_path, "PS19", R)];

% Save: one row per input row (vessel trace)
outDir = wt_path;
stamp = datestr(now, 'yyyymmdd_HHMMSS');
writetable(T, fullfile(outDir, ['pO2_perVessel_' stamp '.csv']));
fprintf('Saved pO2_perVessel_%s.csv (%d vessel traces) in %s\n', stamp, height(T), outDir);

% One value per mouse per vessel type
meas = {'baseline','first_peak','second_peak','first_peak_net','second_peak_net', ...
    'first_peak_norm','second_peak_norm','AUC_net'};
if strcmpi(mouseStat, 'median'), f = @(x) median(x, 'omitnan'); else, f = @(x) mean(x, 'omitnan'); end
[g, mouse_id, genotype, vessel_type] = findgroups(T.mouse_id, T.genotype, T.vessel_type);
M = table(mouse_id, genotype, vessel_type, splitapply(@numel, T.row, g), ...
    'VariableNames', {'mouse_id','genotype','vessel_type','nVessels'});
for k = 1:numel(meas), M.(meas{k}) = splitapply(f, T.(meas{k}), g); end
M = sortrows(M, {'vessel_type','genotype','mouse_id'}, {'ascend','descend','ascend'});   % WT first
writetable(M, fullfile(outDir, ['pO2_perMouse_' stamp '.csv']));
fprintf('Saved pO2_perMouse_%s.csv (%s of vessels per mouse)\n', stamp, mouseStat);

vtypes = unique(T.vessel_type, 'stable');
[~, ia] = unique(M.genotype + "|" + M.mouse_id, 'stable');
mice   = [M.genotype(ia) M.mouse_id(ia)];                   % [genotype mouse] per mouse
[~, o] = sort(mice(:,1) ~= "WT"); mice = mice(o, :);          % WT mice first
for m = 1:numel(prismMeasures)
    var = prismMeasures{m};
    % column table per vessel type: WT | PS19, one row per mouse
    for v = 1:numel(vtypes)
        Mv = M(M.vessel_type == vtypes(v), :);
        w = Mv.(var)(Mv.genotype == "WT"); q = Mv.(var)(Mv.genotype == "PS19");
        out = cell(max(numel(w), numel(q)) + 1, 2); out(:) = {''};
        out(1, :) = {'WT','PS19'};
        out(1 + (1:numel(w)), 1) = num2cell(w); out(1 + (1:numel(q)), 2) = num2cell(q);
        writecell(out, fullfile(outDir, sprintf('pO2_perMouse_%s_%s_%s.csv', vtypes(v), var, stamp)));
    end
    % grouped table: rows = vessel types, one column per mouse (same column in every row)
    out = cell(numel(vtypes) + 1, size(mice, 1) + 1); out(:) = {''};
    out(1, 1) = {'vessel'};
    out(1, 2:end) = cellstr(mice(:,1) + "_" + mice(:,2))';
    for v = 1:numel(vtypes)
        out{v + 1, 1} = char(vtypes(v));
        for k = 1:size(mice, 1)
            hit = M.vessel_type == vtypes(v) & M.genotype == mice(k,1) & M.mouse_id == mice(k,2);
            if any(hit), out{v + 1, k + 1} = M.(var)(hit); end
        end
    end
    writecell(out, fullfile(outDir, sprintf('pO2_grouped_%s_%s.csv', var, stamp)));
end
for v = 1:numel(vtypes)
    fprintf('Vessel %s: WT %d mice, PS19 %d mice\n', vtypes(v), ...
        nnz(M.vessel_type == vtypes(v) & M.genotype == "WT"), nnz(M.vessel_type == vtypes(v) & M.genotype == "PS19"));
end
end

%% ---------------------------------------------------------------------
function T = processGroup(files, path, genotype, R)
T = table();
need = max([R.base R.stim R.first R.second]);
for i = 1:numel(files)
    mouse = string(erase(files{i}, '.csv'));
    C = readcell(fullfile(path, files{i}));
    labels = string(C(2:end, 1));
    X = cellfun(@toNum, C(2:end, 2:end));
    for r = 1:size(X, 1)
        tr = X(r, :);
        if numel(tr) < need || ismissing(labels(r)) || labels(r) == ""
            continue
        end
        b  = mean(tr(R.base), 'omitnan');
        p1 = max(tr(R.first), [], 'omitnan');
        p2 = mean(tr(R.second), 'omitnan');
        %p2 = median(tr(R.second),'all', 'omitnan');
        auc = trapz(tr(R.stim) - b) * R.dt;
        T = [T; table(mouse, string(genotype), strtrim(labels(r)), r, b, ...
            p1, p2, p1 - b, p2 - b, p1 / b, p2 / b, auc, ...
            'VariableNames', {'mouse_id','genotype','vessel_type','row','baseline', ...
            'first_peak','second_peak','first_peak_net','second_peak_net', ...
            'first_peak_norm','second_peak_norm','AUC_net'})]; %#ok<AGROW>
    end
end
end

function x = toNum(c)
if isnumeric(c) && isscalar(c), x = double(c); else, x = str2double(string(c)); end
if isempty(x) || ismissing(x), x = NaN; end
end

function [files, basePath] = resolveCsvList(list, root, label)
% Turn a list of paths / wildcards into a cell array of full paths.

basePath = '';
files = {};

if isempty(list)
    fprintf('Select CSV files for %s mice\n', label);
    [f, p] = uigetfile('*.csv', sprintf('Select %s CSV files', label), 'MultiSelect', 'on');
    if isequal(f, 0), return; end
    if ischar(f), f = {f}; end
    files = fullfile(p, f(:));
    return
end

if ischar(list), list = {list}; end
for k = 1:numel(list)
    entry = list{k};
    if ~isempty(root), entry = fullfile(root, entry); end
    if contains(entry, '*')
        d = dir(entry);
        if isempty(d)
            warning('%s: no file matches %s', label, entry);
        end
        for j = 1:numel(d)
            files{end+1, 1} = fullfile(d(j).folder, d(j).name);
        end
    else
        if ~isfile(entry)
            error('%s: file not found: %s', label, entry);
        end
        files{end+1, 1} = entry;
    end
end

files = unique(files, 'stable');
fprintf('%s: %d file(s)\n', label, numel(files));
fprintf('   %s\n', files{:});
end