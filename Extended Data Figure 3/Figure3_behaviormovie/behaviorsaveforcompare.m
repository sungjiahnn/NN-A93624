% Behavior Analysis per Session

clear; clc;

%% USER INPUT 
mouse_id = 'Syn45F';
genotype = 'PS19';    % 'WT' or 'PS19'

%% LOAD DATA
load('behaviorcategory.mat','category');

nFrames = length(category);

samplingRate = 120;   % Hz, from the acquisition settings


% True rest detection

trueresting = zeros(size(category)); % 0 = non-rest, 1 = transient, 2 = true rest

i = 1;
while i <= nFrames
    
    if category(i) == 0
        start_idx = i;
        
        % find end of rest bout
        while i <= nFrames && category(i) == 0
            i = i + 1;
        end
        
        end_idx = i - 1;
        bout_length = end_idx - start_idx + 1;
        
        threshold = floor(3 * samplingRate);
        
        for j = start_idx:end_idx
            if (j - start_idx + 1) > threshold
                trueresting(j) = 2; % true rest
            else
                trueresting(j) = 1; % transient rest
            end
        end
        
    else
        i = i + 1;
    end
end


% Time fractions
% rest split
true_rest_frac = sum(trueresting == 2) / nFrames;
transient_rest_frac = sum(trueresting == 1) / nFrames;

% other behaviors
behav_frac = zeros(1,5); % behaviors 1–5

for b = 1:5
    behav_frac(b) = sum(category == b) / nFrames;
end

% final vector:
% [transient rest, true rest, motion, motion+whisk, whisk, puff whisk, puff both]
behavior_vector = [transient_rest_frac, true_rest_frac, behav_frac];

% Rest fragmentation metrics
% find rest bouts
is_rest = category == 0;
rest_starts = find(diff([0 is_rest]) == 1);
rest_ends   = find(diff([is_rest 0]) == -1);

bout_lengths = rest_ends - rest_starts + 1;

% convert to seconds
bout_lengths_sec = bout_lengths / samplingRate;

% metrics
num_bouts = length(bout_lengths_sec);
mean_bout = mean(bout_lengths_sec);
median_bout = median(bout_lengths_sec);

% Save results
result = struct();

% metadata
result.mouse_id = mouse_id;
result.genotype = genotype;

% behavior
result.behavior_vector = behavior_vector;

% rest metrics
result.true_rest_frac = true_rest_frac;
result.transient_rest_frac = transient_rest_frac;

% fragmentation
result.num_rest_bouts = num_bouts;
result.mean_rest_bout = mean_bout;
result.median_rest_bout = median_bout;

% optional raw counts
result.total_frames = nFrames;

[~, folder_name] = fileparts(pwd);
filename = [folder_name '_result.mat'];
save(filename, 'result');
