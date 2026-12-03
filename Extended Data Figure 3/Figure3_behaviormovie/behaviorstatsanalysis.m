% Group-level behavior analysis
clear; clc;

%% Load all results
% Collect every *_result.mat under this folder and its subfolders
files = dir(fullfile(pwd, '**', '*_result.mat'));

allResults = [];
for i = 1:length(files)
    if startsWith(files(i).name, '._')      % skip macOS resource forks
        continue
    end
    data = load(fullfile(files(i).folder, files(i).name));   
    allResults = [allResults; data.result];
end

fprintf('loaded %d result files\n', numel(allResults));

% Aggregate per mouse
mouse_ids = {allResults.mouse_id};
unique_mice = unique(mouse_ids);

mouse_data = struct();

for i = 1:length(unique_mice)
    
    m = unique_mice{i};
    idx = strcmp(mouse_ids, m);
    
    subset = allResults(idx);
    
    mouse_data(i).mouse_id = m;
    mouse_data(i).genotype = subset(1).genotype;
    
    % average across sessions
    mouse_data(i).behavior_vector = mean(cat(1,subset.behavior_vector),1);
    
    % rest metrics
    mouse_data(i).true_rest = mean([subset.true_rest_frac]);
    mouse_data(i).num_bouts = mean([subset.num_rest_bouts]);
    mouse_data(i).mean_bout = mean([subset.mean_rest_bout]);
end

% Split WT vs PS19
genotypes = {mouse_data.genotype};

wt = mouse_data(strcmp(genotypes,'WT'));
ps19 = mouse_data(strcmp(genotypes,'PS19'));

wt_mat = cat(1,wt.behavior_vector);
ps19_mat = cat(1,ps19.behavior_vector);

% Stats per behavior
labels = {'transient rest','true rest','motion','motion+whisk',...
          'whisk','puff whisk','puff+motion'};

pvals = zeros(1,7);

for b = 1:7
    pvals(b) = ranksum(wt_mat(:,b), ps19_mat(:,b));
end

disp('P-values per behavior:')
for b = 1:7
    fprintf('%s: p = %.4f\n', labels{b}, pvals(b));
end

% True rest comparison
wt_true = [wt.true_rest]';
ps19_true = [ps19.true_rest]';

[p_rest,~] = ranksum(wt_true, ps19_true);

fprintf('\nTrue Rest Comparison: p = %.4f\n', p_rest);

% Rest fragmentation 
wt_bouts = [wt.num_bouts]';
ps19_bouts = [ps19.num_bouts]';

[p_bouts,~] = ranksum(wt_bouts, ps19_bouts);

fprintf('Rest Bout Number: p = %.4f\n', p_bouts);

wt_meanbout = [wt.mean_bout]';
ps19_meanbout = [ps19.mean_bout]';

[p_meanbout,~] = ranksum(wt_meanbout, ps19_meanbout);

fprintf('Mean Rest Bout Length: p = %.4f\n', p_meanbout);

% Plot
figure;
set(gcf, 'Position', [100 100 1200 600])

tiledlayout(2,4)

for b = 1:7
    nexttile
    hold on
    
    scatter(ones(size(wt_mat(:,b))), wt_mat(:,b), 50, 'o')
    scatter(2*ones(size(ps19_mat(:,b))), ps19_mat(:,b), 50,'o')
    
    boxplot([wt_mat(:,b); ps19_mat(:,b)], ...
        [ones(size(wt_mat(:,b))); 2*ones(size(ps19_mat(:,b)))], ...
        'Labels',{'WT','PS19'})
    
    title({labels{b}, ['p=' num2str(pvals(b),'%.3f')]})
    ylabel('Fraction of time')
    xlim([0.5 2.5])
end

sgtitle('Behavior Comparison WT vs PS19')

% Export source data
S = table();
S.genotype = {mouse_data.genotype}';
S.mouse    = {mouse_data.mouse_id}';

bmat = cat(1, mouse_data.behavior_vector);          % nMouse x 7
for b = 1:numel(labels)
    S.(matlab.lang.makeValidName(labels{b})) = bmat(:,b);
end

S.true_rest_fraction = [mouse_data.true_rest]';
S.num_rest_bouts     = [mouse_data.num_bouts]';
S.mean_rest_bout     = [mouse_data.mean_bout]';

S = sortrows(S, {'genotype','mouse'}, {'descend','ascend'});   % WT first
writetable(S, 'SourceData_behavior_perMouse.csv');
fprintf('SourceData_behavior_perMouse.csv : %d mice\n', height(S));

% Save
save('group_behavior_stats.mat','mouse_data','pvals','p_rest','p_bouts','p_meanbout');
disp('Group analysis complete');