function plot_pO2_traces_WT_vs_PS19()

    % Parameters
    resample_time = 0:0.1:60;  % 10 Hz
    baseline_range = find(resample_time >= 10 & resample_time <= 15);
    vessel_types = {'a', 'v', 'c'};
    resample_time = 0:0.1:60;  % 10 Hz smoothing
    time = [];  

    % Prompt user to select WT files 
    disp("Select CSV files for WT mice");
    [wt_files, wt_path] = uigetfile('*.csv', 'Select WT CSV files', 'MultiSelect', 'on');
    if isequal(wt_files, 0), return; end
    if ischar(wt_files), wt_files = {wt_files}; end

    % Prompt user to select PS19 files
    disp("Select CSV files for PS19 mice");
    [ps_files, ps_path] = uigetfile('*.csv', 'Select PS19 CSV files', 'MultiSelect', 'on');
    if isequal(ps_files, 0), return; end
    if ischar(ps_files), ps_files = {ps_files}; end

    % Get time vector from first WT file
    first_file = readcell(fullfile(wt_path, wt_files{1}));
    time = cell2mat(first_file(1,2:end));

    % Process groups with smoothing
    data.WT = process_group(wt_files, wt_path, vessel_types, baseline_range, time, resample_time);
    data.PS19 = process_group(ps_files, ps_path, vessel_types, baseline_range, time, resample_time);

    outDir = wt_path;  

    % Plot for each vessel type
    for v = 1:length(vessel_types)
        vt = vessel_types{v};
        plot_group(data, resample_time, vt, false);
        plot_group(data, resample_time, vt, true);
        export_traces(data, time, vt, false, outDir);   % raw
        %export_traces(data, time, vt, true,  outDir);   % normalized
    end


end

function group_data = process_group(file_list, path, vessel_types, baseline_range, time, resample_time)
    group_data.raw  = struct();   % interpolated to resample_time - used for the figure
    group_data.norm = struct();
    group_data.rawO = struct();   % original time points - used for the CSV
    group_data.normO = struct();
    group_data.name = struct();

    base_orig = find(time >= 10 & time <= 15);        % same baseline window, original grid

    for v = 1:length(vessel_types)
        vt = vessel_types{v};
        group_data.raw.(vt)   = [];  group_data.norm.(vt)  = [];
        group_data.rawO.(vt)  = [];  group_data.normO.(vt) = [];
        group_data.name.(vt)  = {};
    end

    for i = 1:length(file_list)
        T = readcell(fullfile(path, file_list{i}));
        labels = string(T(2:end, 1));
        traces = cell2mat(T(2:end, 2:end));
        [~, mouseName] = fileparts(file_list{i});

        for v = 1:length(vessel_types)
            vt = vessel_types{v};
            idx = labels == vt;
            if ~any(idx), continue; end
            vessel_traces = traces(idx, :);

            % original time points (for the CSV)
            mean_orig = mean(vessel_traces, 1, 'omitnan');
            base_o    = mean(mean_orig(base_orig), 'omitnan');
            group_data.rawO.(vt)(end+1, :)  = mean_orig;
            group_data.normO.(vt)(end+1, :) = mean_orig / base_o;

            % interpolated to 10 Hz (for the figure)
            smoothed = nan(size(vessel_traces, 1), length(resample_time));
            for j = 1:size(vessel_traces, 1)
                smoothed(j, :) = interp1(time, vessel_traces(j, :), resample_time, 'pchip');
            end
            mean_raw = mean(smoothed, 1, 'omitnan');
            baseline = mean(mean_raw(baseline_range), 'omitnan');
            group_data.raw.(vt)(end+1, :)  = mean_raw;
            group_data.norm.(vt)(end+1, :) = mean_raw / baseline;

            group_data.name.(vt){end+1} = mouseName;
        end
    end
end

function plot_group(data, time, vessel_type, normalized)
    % Prepare data
    groupnames = {'WT', 'PS19'};
    color_map = {[0 0.45 0.74], [0.85 0.33 0.1]};
    fill_map  = {[0.7 0.85 1], [1 0.8 0.7]};

    % Fixed axis limits: same scale for every vessel type so panels are comparable
    xLim = [10 60];
    if normalized
        yLim = [0.85 1.3];
    else
        yLim = [15 55];
    end
    markerTimes = [15 30 45];   % vertical guide lines (s)

    fig_tag = sprintf('%s - %s', vessel_type, tern(normalized, 'Normalized', 'Raw'));
    figure('Name', fig_tag); hold on;

    % Guide lines first, so the traces are drawn on top of them
    for t = markerTimes
        xline(t, '--', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
    end

    for g = 1:2
        name = groupnames{g};
        traces = tern(normalized, data.(name).norm.(vessel_type), data.(name).raw.(vessel_type));
        if isempty(traces), continue; end
        mean_trace = nanmean(traces, 1);
        sem_trace = nanstd(traces, 0, 1) ./ sqrt(size(traces, 1));
        % Shaded error
        fill([time, fliplr(time)], ...
             [mean_trace + sem_trace, fliplr(mean_trace - sem_trace)], ...
             fill_map{g}, 'EdgeColor', 'none', 'FaceAlpha', 0.2, 'HandleVisibility', 'off');
        plot(time, mean_trace, 'Color', color_map{g}, 'LineWidth', 2, ...
             'DisplayName', name);
    end

    if normalized
        yline(1, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    end

    xlim(xLim); ylim(yLim);
    xlabel('Time (s)');
    ylabel(tern(normalized, 'Normalized pO₂', 'pO₂ (mmHg)'));
    title(sprintf('%s Traces (%s)', upper(vessel_type), tern(normalized, 'Normalized', 'Raw')));
    legend('Location', 'best');
    grid off; box on; hold off;
end

function out = tern(cond, a, b)
    % Ternary operator
    out = a;
    if ~cond, out = b; end
end

function export_traces(data, time, vessel_type, normalized, outDir)
% One CSV per vessel type and scaling, at the acquisition time points.
% Column 1 is time; then one column per mouse. The mean and SE drawn in the
% figure are the mean and SE across these columns.

    groupnames = {'WT', 'PS19'};
    field = tern(normalized, 'normO', 'rawO');

    T = table(time(:), 'VariableNames', {'time_s'});
    for g = 1:numel(groupnames)
        gp = groupnames{g};
        M  = data.(gp).(field).(vessel_type);
        nm = data.(gp).name.(vessel_type);
        for k = 1:size(M, 1)
            T.(matlab.lang.makeValidName(sprintf('%s_%s', gp, nm{k}))) = M(k, :)';
        end
    end

    fn = fullfile(outDir, sprintf('SourceData_pO2_%s_%s_perMouse.csv', ...
                  upper(vessel_type), tern(normalized, 'normalized', 'raw')));
    writetable(T, fn);
    fprintf('%s : %d time points, %d mice\n', fn, height(T), width(T) - 1);
end