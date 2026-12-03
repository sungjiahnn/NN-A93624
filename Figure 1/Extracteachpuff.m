clear; clc; 

% Select diameter file
[file, path] = uigetfile('*.mat', 'Select the diameter measurement file');
if isequal(file,0), return; end
load(fullfile(path, file)); 

% Get filename without extension for saving later
[~, baseName, ~] = fileparts(file);
motionDir = dir(fullfile(path, '*motion.fig'));

validIdx = ~startsWith({motionDir.name}, '.');
motionDir = motionDir(validIdx);

if ~isempty(motionDir)
    motionFullPath = fullfile(motionDir(1).folder, motionDir(1).name);
    
    try
        hMotion = openfig(motionFullPath, 'new', 'visible');
        set(hMotion, 'Name', 'Motion Reference', 'NumberTitle', 'off');
        fprintf('Opened: %s\n', motionDir(1).name);
    catch ME
        warning('Found %s but could not open it. Error: %s', motionDir(1).name, ME.message);
    end
else
    warning('No valid file ending in "motion.fig" was found in %s', path);
end

fps=MScanData.notes.frameRate;
finterval=1/fps;

raw_data = MScanData.data.vesselDiameter; 
frameN=length(raw_data);

% Resample onto a uniform 0.1 s
t_original = (1:frameN) / fps;
t_interp = 0.1:0.1:finterval*frameN; % 5 minutes = 300 seconds

data_interp = interp1(t_original, raw_data, t_interp, 'pchip');

% Epoch Extraction
stim_starts = [20, 40, 80, 100, 140, 160, 200, 220, 260, 280];
pre_stim = 5; 
post_stim = 15; 
t_epoch = -pre_stim:0.1:post_stim;
epochs = zeros(length(stim_starts), length(t_epoch));

hSubplots = figure('Name', 'Select Stimulations to Average', 'NumberTitle', 'off');

for i = 1:length(stim_starts)
    start_idx = find(t_interp >= (stim_starts(i) - pre_stim), 1);
    end_idx = start_idx + length(t_epoch) - 1;
    
    if end_idx <= length(data_interp)
        epochs(i, :) = data_interp(start_idx:end_idx);
        
        subplot(2, 5, i);
        plot(t_epoch, epochs(i, :), 'b', 'LineWidth', 1);
        
        title(['Stim ', num2str(i)]);
        subtitle(['Starts at: ', num2str(stim_starts(i)), 's'], 'Color', [0.3 0.3 0.3]);
        
        grid on; 
        xline(0, '--r', 'HandleVisibility', 'off'); % Stim Start
        xline(5, '--r', 'HandleVisibility', 'off'); % Stim End
        
        if i > 5, xlabel('Time (s)'); end
        if mod(i, 5) == 1, ylabel('Diam (\mum)'); end
    end
end

% Select epochs to average
fprintf('\nReview the plots. Enter the indices of stimulations to KEEP.\n');
fprintf('Example: [1 2 4 5 8]\n');
keep_idx = input('Indices to average: ');

if ~isempty(keep_idx)
    avg_trace = mean(epochs(keep_idx, :), 1);
    
    % Final Figure
    hFinal = figure('Name', 'Final Averaged Trace');
    plot(t_epoch, avg_trace, 'k', 'LineWidth', 2);
    title(['Average of ', num2str(length(keep_idx)), ' clean stimulations']);
    xlabel('Time (s)'); ylabel('Diameter');
    grid on; xline(0, '--r'); xline(5, '--r');

    figName = fullfile(path, [baseName, '_fig.fig']);
    savefig(hFinal, figName);
    
    matName = fullfile(path, [baseName, '_mean.mat']);
    save(matName, 'avg_trace', 't_epoch', 'keep_idx');
end