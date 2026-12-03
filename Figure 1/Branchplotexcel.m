clear
close all
[file, path] = uigetfile('*.xlsx');
filename = fullfile(path, file);

C = readcell(filename);

headers = string(C(1,:));   % first row
data    = C(2:end,:);       % all measurements

% Identify metadata columns
col_mouse    = find(strcmpi(headers,'mouse'));
col_genotype = find(strcmpi(headers,'genotype'));
col_order    = find(strcmpi(headers,'order'));

if any([isempty(col_mouse), isempty(col_genotype), isempty(col_order)])
    error('Missing required columns (mouse/genotype/order)')
end


numeric_cols = cellfun(@isnumeric, C(1,:));

col_start = find(numeric_cols,1,'first');
col_end   = find(numeric_cols,1,'last');

% Extract time vector
time = cell2mat(C(1, col_start:col_end));
% shift time from 0–20 → -5–15
time = time - 5;

% Extract signals
signals = cell2mat(data(:, col_start:col_end));

% Extract metadata
mouseID  = string(data(:, col_mouse));
genotype = string(data(:, col_genotype));
order    = string(data(:, col_order));


% Baseline correction (-2 to 0 s)
baseline_idx = time >= -2 & time <= 0;

signals_bc = zeros(size(signals));

for i = 1:size(signals,1)
    base = mean(signals(i,baseline_idx));
    signals_bc(i,:) = (signals(i,:) - base) / base * 100;
end

stim_idx = time >= 0 & time <= 6;
early_idx = time >= 0 & time <= 5;

orders_desired = ["SA25","SA","PA","SPH","1st","2nd"];
orders = orders_desired;
genotypes = ["WT","PS19"];

results = table;

row = 1;

for o = 1:length(orders)
    for g = 1:2
        
        idx = (order == orders(o)) & (genotype == genotypes(g));
        group = signals_bc(idx,:);
        
        peaks = nan(size(group,1),1);
        latency = nan(size(group,1),1);
        
        for i = 1:size(group,1)
            
            trace = group(i,:);
            
            % peak during stimulation
            [p, loc] = max(trace(early_idx));
            peaks(i) = p;
            
            % latency to half-max
            half = p/2;
            t_stim = time(stim_idx);
            trace_stim = trace(stim_idx);
            
            idx_half = find(trace_stim >= half,1,'first');
            
            if ~isempty(idx_half)
                latency(i) = t_stim(idx_half);
            end
        end
        
        results.order(row) = orders(o);
        results.genotype(row) = genotypes(g);
        results.peak_mean(row) = mean(peaks,'omitnan');
        results.peak_se(row)   = std(peaks,'omitnan')/sqrt(sum(~isnan(peaks)));
        results.lat_mean(row)  = mean(latency,'omitnan');
        results.lat_se(row)    = std(latency,'omitnan')/sqrt(sum(~isnan(latency)));
        
        row = row + 1;
    end
end


% Collect per-vessel metrics
peak_all = [];
latency_all = [];
order_all = [];
value1s_all = [];
baseline_all = [];

for i = 1:size(signals_bc,1)
    
    trace = signals_bc(i,:);
    
    % baseline diameter 
    trace_raw = signals(i,:);
    base = mean(trace_raw(baseline_idx), 'omitnan');

    % peak
    [p, loc] = max(trace(early_idx));
    
    % latency
    half = p/2;
    t_stim = time(stim_idx);
    trace_stim = trace(stim_idx);
    
    idx_half = find(trace_stim >= half,1,'first');
    
    if ~isempty(idx_half)
        lat = t_stim(idx_half);
    else
        lat = NaN;
    end
    
    % value at 2 sec
    %val1s = trace(1,71);
    baseline_all(end+1,1) = base;
    peak_all(end+1,1) = p;
    latency_all(end+1,1) = lat;
    %value1s_all(end+1,1) = val1s;
    order_all(end+1,1) = order(i);
end


% Group and plot
orders_desired = ["SA25","SA","PA","SPH","1st","2nd"];
orders = orders_desired;
genotypes = ["WT","PS19"];

% color map for segments
colors = [
    0.6350    0.0780    0.1840   % dark red
    0.8500    0.3250    0.0980   % orange  
    0.4660    0.6740    0.1880   % green
    0.3010    0.7450    0.9330   % cyan
    0.0000    0.4470    0.7410   % blue
    0.4940    0.1840    0.5560   % purple 
];

figure

for g = 1:2
    
    subplot(1,2,g)
    hold on
    
    legend_handles = [];
    legend_labels  = strings(0);

    for o = length(orders):-1:1
        
        idx = (genotype == genotypes(g)) & (order == orders(o));
        group = signals_bc(idx,:);
        
        if isempty(group)
            continue
        end
        
        mean_trace = mean(group,1);
        se_trace   = std(group,[],1) / sqrt(size(group,1));

        % ensure row vectors
        t = time(:)';
        m = mean_trace(:)';
        se = se_trace(:)';
        
        col = colors(o,:);
        
        % shading
        h_fill = fill([t fliplr(t)], ...
                [m+se fliplr(m-se)], ...
                col, 'FaceAlpha',0.1,'EdgeColor','none');
        h_fill.HandleVisibility = 'off';

        % mean line
        h_line = plot(t, m, 'Color', col, 'LineWidth',1.5);

        legend_handles(end+1) = h_line;
        legend_labels(end+1)  = orders(o);
    end
    
    xline(0,'--k');
    xline(5,'--k');
    
    title(genotypes(g))
    xlim([-3 10])
    ylim([-5 25])
    xlabel('Time (s)')
    ylabel('% change')
    grid on
end

legend(legend_handles, legend_labels, 'Location','northeast')    
sgtitle('Vessel responses by genotype')


% Mouse-averaged traces 
figure

for g = 1:2
    
    subplot(1,2,g)
    hold on
    
    legend_handles = [];
    legend_labels  = strings(0);

    for o = length(orders):-1:1
        
        idx = (genotype == genotypes(g)) & (order == orders(o));
        
        if sum(idx) == 0
            continue
        end

        mice = unique(mouseID(idx));
        
        mouse_traces = [];
        
        % average within each mouse
        for m = 1:length(mice)
            
            idx_mouse = idx & (mouseID == mice(m));
            traces_mouse = signals_bc(idx_mouse,:);
            
            if isempty(traces_mouse)
                continue
            end
            
            % average vessels one trace per mouse
            mouse_mean_trace = mean(traces_mouse,1,'omitnan');
            
            mouse_traces(end+1,:) = mouse_mean_trace;
        end

        mean_trace = mean(mouse_traces,1,'omitnan');
        se_trace   = std(mouse_traces,[],1,'omitnan') / sqrt(size(mouse_traces,1));
        
        t = time(:)';
        m = mean_trace(:)';
        se = se_trace(:)';
        
        col = colors(o,:);
        
        % shading (SE across mice)
        h_fill = fill([t fliplr(t)], ...
                [m+se fliplr(m-se)], ...
                col, 'FaceAlpha',0.15,'EdgeColor','none');
        h_fill.HandleVisibility = 'off';
        
        % mean line
        h_line = plot(t, m, 'Color', col, 'LineWidth',2);
        
        legend_handles(end+1) = h_line;
        legend_labels(end+1)  = orders(o);
    end
    
    xline(0,'--k');
    xline(5,'--k');
    
    title(genotypes(g))
    xlim([-3 10])
    ylim([-5 25])
    xlabel('Time (s)')
    ylabel('% change')
    grid on
end

legend(legend_handles, legend_labels, 'Location','northeast')
sgtitle('Mouse-averaged vessel responses (mean ± SE across mice)')

%%%%%%%%%%%%%% stats

orders = ["SA25","SA","PA","SPH","1st","2nd"];
mouse_list = unique(mouseID);

peak_mouse   = [];
lat_mouse    = [];
base_mouse   = [];
geno_mouse   = strings(0,1);
order_mouse  = strings(0,1);

for m = 1:length(mouse_list)
    
    idx_mouse = mouseID == mouse_list(m);
    geno = genotype(find(idx_mouse,1));
    
    for o = 1:length(orders)
        
        idx = idx_mouse & (order == orders(o));
        
        if sum(idx) == 0
            continue
        end
        
        % per-mouse average
        peak_val = mean(peak_all(idx), 'omitnan');
        lat_val  = mean(latency_all(idx), 'omitnan');
        base_val = mean(baseline_all(idx), 'omitnan');
        
        peak_mouse(end+1,1)  = peak_val;
        lat_mouse(end+1,1)   = lat_val;
        base_mouse(end+1,1)  = base_val;
        geno_mouse(end+1,1)  = geno;
        order_mouse(end+1,1) = orders(o);
    end
end

T_out = table;
T_out.Genotype = geno_mouse;
T_out.Order    = order_mouse;
T_out.Baseline = base_mouse;
T_out.Peak     = peak_mouse;
T_out.Latency  = lat_mouse;
writetable(T_out, 'mouse_level_metrics.csv');

p_peak = nan(length(orders),1);

for o = 1:length(orders)
    
    wt = peak_mouse(order_mouse==orders(o) & geno_mouse=="WT");
    ps = peak_mouse(order_mouse==orders(o) & geno_mouse=="PS19");
    
    if ~isempty(wt) && ~isempty(ps)
        p_peak(o) = ranksum(wt, ps);
    end
end

p_lat = nan(length(orders),1);

for o = 1:length(orders)
    
    wt = lat_mouse(order_mouse==orders(o) & geno_mouse=="WT");
    ps = lat_mouse(order_mouse==orders(o) & geno_mouse=="PS19");
    
    if ~isempty(wt) && ~isempty(ps)
        p_lat(o) = ranksum(wt, ps);
    end
end

figure
hold on

colors = [0 0.45 0.85; 0.85 0.2 0.2];

for o = 1:length(orders)
    
    wt = peak_mouse(order_mouse==orders(o) & geno_mouse=="WT");
    ps = peak_mouse(order_mouse==orders(o) & geno_mouse=="PS19");
    
    x = o;
    
    % scatter (per mouse)
    scatter(x-0.15*ones(size(wt)), wt, 50, colors(1,:), 'filled','MarkerFaceAlpha',0.6)
    scatter(x+0.15*ones(size(ps)), ps, 50, colors(2,:), 'filled','MarkerFaceAlpha',0.6)
    
    % mean ± SE
    errorbar(x-0.15, mean(wt), std(wt)/sqrt(length(wt)), 'k','LineWidth',2)
    errorbar(x+0.15, mean(ps), std(ps)/sqrt(length(ps)), 'k','LineWidth',2)
    
    % stats
    if ~isnan(p_peak(o))
        if p_peak(o) < 0.001
            stars = '***';
        elseif p_peak(o) < 0.01
            stars = '**';
        elseif p_peak(o) < 0.05
            stars = '*';
        else
            stars = 'n.s.';
        end
        
        y_max = max([wt; ps]);
        text(x, y_max*1.1, stars, 'HorizontalAlignment','center')
    end
end

xticks(1:length(orders))
xticklabels(orders)

ylabel('Peak % change')
title('Peak response (per mouse)')
legend('WT','PS19')

grid on
set(gca,'FontSize',14)


figure
hold on

colors = [0 0.45 0.85; 0.85 0.2 0.2]; % WT, PS19

for o = 1:length(orders)
    
    wt = lat_mouse(order_mouse==orders(o) & geno_mouse=="WT");
    ps = lat_mouse(order_mouse==orders(o) & geno_mouse=="PS19");
    
    x = o;
    
    % scatter (each mouse)
    scatter(x-0.15*ones(size(wt)), wt, 50, colors(1,:), ...
        'filled','MarkerFaceAlpha',0.6)
    
    scatter(x+0.15*ones(size(ps)), ps, 50, colors(2,:), ...
        'filled','MarkerFaceAlpha',0.6)
    
    % mean ± SE
    if ~isempty(wt)
        errorbar(x-0.15, mean(wt), std(wt)/sqrt(length(wt)), ...
            'k','LineWidth',2)
    end
    
    if ~isempty(ps)
        errorbar(x+0.15, mean(ps), std(ps)/sqrt(length(ps)), ...
            'k','LineWidth',2)
    end
    
    % stats (Mann–Whitney)
    if ~isempty(wt) && ~isempty(ps)
        p = ranksum(wt, ps);
        
        if p < 0.001
            stars = '***';
        elseif p < 0.01
            stars = '**';
        elseif p < 0.05
            stars = '*';
        else
            stars = 'n.s.';
        end
        
        % place star above data
        y_max = max([wt; ps]);
        y_min = min([wt; ps]);
        y_range = y_max - y_min;
        
        y_text = y_max + 0.15*y_range;   % adaptive spacing
        
        text(x, y_text, stars, ...
            'HorizontalAlignment','center','FontSize',12)
    end
end

xticks(1:length(orders))
xticklabels(orders)

ylabel('Latency (s)')
title('Latency to half-max (per mouse)')

legend({'WT','PS19'}, 'Location','best')

grid on
set(gca,'FontSize',14)


% remove NaNs
valid = ~isnan(latency_all) & ~isnan(peak_all);
%valid = ~isnan(peak_all) & ~isnan(value1s_all);

latency_all  = latency_all(valid);
%value1s_all  = value1s_all(valid);
peak_all     = peak_all(valid);
genotype_all = genotype(valid);
order_all    = order(valid);


% Export data for GraphPad Prism
peak_all     = peak_all(:);
latency_all  = latency_all(:);
baseline_all = baseline_all(:);
order_all    = string(order_all(:));
genotype_all = string(genotype_all(:));
mouseID_all  = string(mouseID(:));   % original mouseID

valid = ~isnan(latency_all) & ~isnan(peak_all);

T = table;

T.Mouse    = mouseID_all(valid);
T.Genotype = genotype_all(valid);
T.Order    = order_all(valid);
T.Baseline  = baseline_all(valid);  
T.Peak     = peak_all(valid);
T.Latency  = latency_all(valid);

% save
%writetable(T, 'vascular_response_metrics.csv');

disp('CSV file saved: vascular_response_metrics.csv')


% Export trace mean +/- SE for Source Data (vessel level, as plotted)
orders_out    = ["SA25","SA","PA","SPH","1st","2nd"];
genotypes_out = ["WT","PS19"];

Tsrc = table(time(:), 'VariableNames', {'time_s'});

for g = 1:numel(genotypes_out)
    for o = 1:numel(orders_out)

        idx   = (genotype == genotypes_out(g)) & (order == orders_out(o));
        group = signals_bc(idx, :);          % vessels x time, baseline-corrected %

        tag = matlab.lang.makeValidName(genotypes_out(g) + "_" + orders_out(o));

        if isempty(group)
            Tsrc.(tag + "_mean") = nan(numel(time), 1);
            Tsrc.(tag + "_SEM")  = nan(numel(time), 1);
            Tsrc.(tag + "_n")    = zeros(numel(time), 1);
            continue
        end

        % n per time point, so missing samples are visible in the file
        nvec = sum(~isnan(group), 1)';
        m    = mean(group, 1, 'omitnan')';
        sem  = (std(group, [], 1, 'omitnan') ./ sqrt(max(sum(~isnan(group), 1), 1)))';
        sem(nvec < 2) = NaN;                 % SEM undefined with fewer than 2 vessels

        Tsrc.(tag + "_mean") = m;
        Tsrc.(tag + "_SEM")  = sem;
        Tsrc.(tag + "_n")    = nvec;
    end
end

writetable(Tsrc, 'SourceData_Fig1_traces_vessel.csv');
fprintf('Saved SourceData_Fig1_traces_vessel.csv (%d time points, %d columns)\n', ...
        height(Tsrc), width(Tsrc));

% How many vessels and mice went into each trace - for the legend
fprintf('\n%-6s %-6s %6s %6s\n', 'geno', 'seg', 'nVess', 'nMice');
for g = 1:numel(genotypes_out)
    for o = 1:numel(orders_out)
        idx = (genotype == genotypes_out(g)) & (order == orders_out(o));
        fprintf('%-6s %-6s %6d %6d\n', genotypes_out(g), orders_out(o), ...
                nnz(idx), numel(unique(mouseID(idx))));
    end
end