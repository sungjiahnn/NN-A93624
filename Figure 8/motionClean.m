function [z, x, base, motion] = motionClean(D, Fs, thr)
% motionClean  Clean the frame-difference displacement trace from *Mresults.mat
%   and convert it to a drift-free, noise-normalized motion score.
%
%   [z, x, base, motion] = motionClean(D, Fs, thr)
%     D    : displacement (one value per video frame)
%     Fs   : video sampling rate (Hz)
%     thr  : (optional) threshold on z; if given, motion (logical) is returned
%   Outputs
%     z      : motion score = (cleaned - baseline) / local noise, lightly smoothed
%     x      : cleaned displacement (duplicate frames filled, short spikes removed)
%     base   : slow baseline (rolling 20th percentile)
%     motion : z > thr, with gaps < 0.5 s merged and bouts < 0.2 s removed (boutCleanup.m)
%
% Steps
%   1) Duplicate frames: the screen recording repeats ~1 in 6 frames, which gives
%      displacement ~0 on those frames. These are filled by linear interpolation.
%   2) Short spikes (1-2 frames, e.g. a periodic artifact every 1.25 s) are removed
%      with a 7-frame moving median. Real movements last much longer than this.
%   3) Baseline drift (e.g. IR lamp dimming, steps after the mouse shifts position)
%      is removed by subtracting a rolling 20th percentile (10-s window).
%   4) The result is divided by the local noise level (rolling median of |x - base|,
%      30-s window), so the same threshold works when overall brightness changes.

D = double(D(:)');
n = numel(D);

% 1) fill duplicate frames
dupThr = 0.2 * median(D(D > prctile(D, 30)));
x = D;
x(x < dupThr) = NaN;
x = fillmissing(x, 'linear', 'EndValues', 'nearest');

% 2) remove 1-2 frame spikes
x = movmedian(x, 7);

% 3) baseline: 20th percentile in a 10-s window, evaluated every 1 s and interpolated
half = round(5 * Fs);
centers = 1:round(Fs):n;
bv = zeros(size(centers));
for k = 1:numel(centers)
    w = max(1, centers(k)-half) : min(n, centers(k)+half);
    bv(k) = prctile(x(w), 20);
end
base = interp1(centers, bv, 1:n, 'linear', 'extrap');
base = movmean(base, round(Fs));
xc = x - base;

% 4) normalize by local noise
noise = movmedian(abs(xc), round(30 * Fs));
noise(noise <= 0) = eps;
z = movmean(xc ./ noise, round(0.25 * Fs));

% optional: threshold + bout cleanup
if nargin >= 3
    motion = boutCleanup(z > thr, Fs, true);         % merge gaps < 0.5 s, drop bouts < 0.2 s
else
    motion = [];
end
end
