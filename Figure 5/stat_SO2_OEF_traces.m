% Sung Ji Ahn 2025
% Intravascular sO2 and OEF traces, WT vs PS19.
% Statistics are taken from the original time base; traces are interpolated
% to a uniform grid for display only.

function stat_SO2_OEF_traces()

vessel_types = {'a', 'v'};
plot_time    = 0:0.1:60;          % uniform grid, display only

% time windows (s)
win.peak1    = [17 19];
win.peak2    = [35 45];
win.baseline = [10 15];
win.stim     = [15 45];
win.recovery = [45 55];

disp('Select CSV files for WT mice');
[wt_files, wt_path] = uigetfile('*.csv', 'Select WT CSV files', 'MultiSelect', 'on');
if isequal(wt_files, 0), return; end
if ischar(wt_files), wt_files = {wt_files}; end

disp('Select CSV files for PS19 mice');
[ps_files, ps_path] = uigetfile('*.csv', 'Select PS19 CSV files', 'MultiSelect', 'on');
if isequal(ps_files, 0), return; end
if ischar(ps_files), ps_files = {ps_files}; end

% time vector is taken from the first WT file and assumed common to all
first = readcell(fullfile(wt_path, wt_files{1}));
time  = cell2mat(first(1, 2:end));

data.WT   = process_group(wt_files, wt_path, vessel_types, time);
data.PS19 = process_group(ps_files, ps_path, vessel_types, time);

plot_sO2_and_OEF(data, time, plot_time);
export_window_summary(data, time, win);
export_oef_traces(data, time);

end

%% ------------------------------------------------------------------
function g = process_group(file_list, path, vessel_types, time)
% One row per mouse per vessel type. Vessel traces of the same type in the
% same mouse are averaged as pO2, and the mean pO2 is then converted to
% saturation.

for v = 1:numel(vessel_types)
    g.sO2.(vessel_types{v}) = [];
    g.mouse.(vessel_types{v}) = strings(0, 1);
end

for i = 1:numel(file_list)
    T      = readcell(fullfile(path, file_list{i}));
    labels = string(T(2:end, 1));
    traces = cell2mat(T(2:end, 2:end));

    if size(traces, 2) ~= numel(time)
        error('%s has %d time points, expected %d', ...
            file_list{i}, size(traces, 2), numel(time));
    end

    for v = 1:numel(vessel_types)
        vt  = vessel_types{v};
        idx = labels == vt;
        if ~any(idx), continue; end

        mean_pO2 = mean(traces(idx, :), 1, 'omitnan');

        g.sO2.(vt)(end+1, :)   = hill(mean_pO2);
        g.mouse.(vt)(end+1, 1) = string(file_list{i});
    end
end
end

function s = hill(pO2)
s = (pO2.^2.59) ./ (pO2.^2.59 + 40.2^2.59);
end

function oef = oef_of(sa, sv)
oef = (sa - sv) ./ sa;
end

%% ------------------------------------------------------------------
function plot_sO2_and_OEF(data, time, plot_time)
groups = {'WT', 'PS19'};
colors = {[0 0.45 0.74], [0.85 0.33 0.1]};

figure('Name', 'sO2');
hold on;
for k = 1:2
    c = colors{k};
    band(plot_time, regrid(data.(groups{k}).sO2.a, time, plot_time), c);
    band(plot_time, regrid(data.(groups{k}).sO2.v, time, plot_time), c);
end
xlim([5 60]);
xlabel('Time (s)'); ylabel('sO_2'); title('sO_2');

figure('Name', 'OEF');
hold on;
for k = 1:2
    sa  = data.(groups{k}).sO2.a;
    sv  = data.(groups{k}).sO2.v;
    n   = min(size(sa, 1), size(sv, 1));
    oef = oef_of(sa(1:n, :), sv(1:n, :));
    band(plot_time, regrid(oef, time, plot_time), colors{k});
end
xlim([5 60]);
xlabel('Time (s)'); ylabel('OEF'); title('OEF');
end

%%========================================================
function out = regrid(M, time, plot_time)
% Interpolate each row onto the display grid.
out = nan(size(M, 1), numel(plot_time));
for i = 1:size(M, 1)
    out(i, :) = interp1(time, M(i, :), plot_time, 'pchip');
end
end

function band(t, M, c)
% Mean across mice with its standard error.
m  = mean(M, 1, 'omitnan');
se = std(M, 0, 1, 'omitnan') ./ sqrt(size(M, 1));
fill([t, fliplr(t)], [m+se, fliplr(m-se)], c, ...
    'FaceAlpha', 0.2, 'EdgeColor', 'none');
plot(t, m, 'Color', c, 'LineWidth', 2);
end

function export_window_summary(data, time, win)
% sO2 per vessel type and OEF per mouse, averaged over each time window.
% OEF needs both vessel types, so it is written on the arteriole row and
% left empty on the venule row.

groups  = {'WT', 'PS19'};
vessels = {'a', 'v'};
rows    = {};
header  = {'Group', 'Mouse', 'Vessel', 'sO2_Peak1', 'sO2_Peak2', ...
           'OEF_Peak1', 'OEF_Peak2', 'OEF_baseline', 'OEF_stim', 'OEF_recovery'};

for k = 1:2
    group = groups{k};
    for v = 1:2
        vt  = vessels{v};
        S   = data.(group).sO2.(vt);
        ids = data.(group).mouse.(vt);

        for i = 1:size(S, 1)
            sa_row = S(i, :);
            if strcmp(vt, 'a') && i <= size(data.(group).sO2.v, 1)
                o = oef_of(sa_row, data.(group).sO2.v(i, :));
                oefw = {wmean(o, time, win.peak1), wmean(o, time, win.peak2), ...
                        wmean(o, time, win.baseline), wmean(o, time, win.stim), ...
                        wmean(o, time, win.recovery)};
            else
                oefw = {NaN, NaN, NaN, NaN, NaN};
            end

            rows(end+1, :) = [{group, char(ids(i)), vt, ...
                wmean(sa_row, time, win.peak1), ...
                wmean(sa_row, time, win.peak2)}, oefw]; 
        end
    end
end

cell2csv('sO2_OEF_windows_by_mouse.csv', [header; rows]);
disp('Wrote sO2_OEF_windows_by_mouse.csv');
end

function m = wmean(trace, time, window)
m = mean(trace(time >= window(1) & time <= window(2)), 'omitnan');
end

function export_oef_traces(data, time)
% Full OEF traces on the original time base, one row per mouse.

groups = {'WT', 'PS19'};
rows   = {};
header = [{'Group', 'Mouse'}, ...
          arrayfun(@(t) sprintf('t%.1f', t), time, 'UniformOutput', false)];

for k = 1:2
    group = groups{k};
    sa    = data.(group).sO2.a;
    sv    = data.(group).sO2.v;
    ids   = data.(group).mouse.a;
    n     = min(size(sa, 1), size(sv, 1));

    for i = 1:n
        rows(end+1, :) = [{group, char(ids(i))}, ...
            num2cell(oef_of(sa(i, :), sv(i, :)))]; 
    end
end

cell2csv('OEF_traces_by_mouse.csv', [header; rows]);
disp('Wrote OEF_traces_by_mouse.csv (original time base)');
end

function cell2csv(filename, cellArray)
fid = fopen(filename, 'w');
for i = 1:size(cellArray, 1)
    for j = 1:size(cellArray, 2)
        v = cellArray{i, j};
        if isnumeric(v)
            fprintf(fid, '%g', v);
        else
            fprintf(fid, '%s', v);
        end
        if j ~= size(cellArray, 2)
            fprintf(fid, ',');
        end
    end
    fprintf(fid, '\n');
end
fclose(fid);
end
