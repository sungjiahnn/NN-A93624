function [states, frames, sess] = ensembleStateSession(matfile, opt)
% ensembleStateSession  One session: significant ensemble frames by behavior state.
%
% Binary activity from region.onsets / region.offsets (silent cells excluded);
% ensemble value = % of cells active per imaging frame; threshold = the pctl-th
% percentile of nShuffle pooled circular shuffles (Moda-Sava et al. 2019).
% Behavior per frame from behaviorcategory.mat: rest is split into trueRest
% (bout longer than trueRestSec) and transientRest, a whole puff window counts as
% airpuffMotion if the mouse moved at any point in it, and a frame is labeled only
% when at least minFrac of its time has one behavior. Definitions match
% ensembleByBehavior.m.
%
% opt     : pctl, nShuffle, seed, excludeSilent, trueRestSec, minFrac
% states  : one row per state - state, nFrames, timeSec, nSigFrames,
%           pctFramesSignificant, meanEnsemblePct, medianEnsemblePct
% frames  : one row per labeled significant frame - state, ensemblePct, frame, time_s
% sess    : nCells, nCellsAll, threshold, durImg, durBeh, tmpres, frameCode,
%           pct, sig, catNames, nSigUnlabeled

catNames = ["trueRest","spontaneousWhisking","transientRest","motionNoPuff","airpuff","airpuffMotion"];

% Binary activity (cells x imaging frames) from calciumdx onsets / offsets
S = load(matfile, 'region'); region = S.region;
ncells = numel(region.contours);
len    = size(region.traces, 2);
tmpres = region.timeres;
B = false(ncells, len);
for c = 1:ncells
    on = region.onsets{c}; off = region.offsets{c};
    for d = 1:numel(on), B(c, on(d):off(d)) = true; end
end
if opt.excludeSilent, B = B(any(B, 2), :); end       % drop cells with no transients
nc  = size(B, 1);
pct = mean(B, 1) * 100;                              % % of cells active per frame

% Significance threshold: random circular shift per cell, pctl of the pooled distribution
rng(opt.seed);
shufPct = zeros(opt.nShuffle, len);
rows = repmat((1:nc)', 1, len); cols = 0:len-1;
for s = 1:opt.nShuffle
    lag = randi(len, nc, 1) - 1;
    idx = mod(cols - lag, len) + 1;
    shufPct(s, :) = mean(B(rows + (idx - 1) * nc), 1) * 100;
end
thr = prctile(shufPct(:), opt.pctl);
sig = pct > thr;

% Behavior label per imaging frame
bf = fullfile(fileparts(matfile), 'behaviorcategory.mat');
if ~isfile(bf), error('No behaviorcategory.mat in %s', fileparts(matfile)); end
[frameCode, durBeh] = behaviorFrameCode(bf, len, tmpres, opt.trueRestSec, opt.minFrac);

% Per state: time, significant frames, ensemble value of those frames
n = numel(catNames);
[nFr, nSig, meanEns, medEns] = deal(nan(n, 1));
for c = 1:n
    inC = frameCode == c;
    nFr(c)  = nnz(inC);
    nSig(c) = nnz(inC & sig);
    if nSig(c) > 0
        meanEns(c) = mean(pct(inC & sig));
        medEns(c)  = median(pct(inC & sig));
    end
end
pctSig = 100 * nSig ./ max(nFr, 1);
pctSig(nFr == 0) = NaN;
states = table(catNames', nFr, nFr * tmpres, nSig, pctSig, meanEns, medEns, ...
    'VariableNames', {'state','nFrames','timeSec','nSigFrames','pctFramesSignificant', ...
    'meanEnsemblePct','medianEnsemblePct'});

% Every significant frame with a label
f = find(sig & frameCode > 0)';
frames = table(catNames(frameCode(f))', pct(f)', f, (f - 0.5) * tmpres, ...
    'VariableNames', {'state','ensemblePct','frame','time_s'});

sess = struct('nCells', nc, 'nCellsAll', ncells, 'threshold', thr, ...
    'durImg', len * tmpres, 'durBeh', durBeh, 'tmpres', tmpres, 'frameCode', frameCode, ...
    'pct', pct, 'sig', sig, 'catNames', catNames, ...
    'nSigUnlabeled', nnz(sig & frameCode == 0));
end

%% ---------------------------------------------------------------------
function [frameCode, durBeh] = behaviorFrameCode(bf, len, tmpres, trueRestSec, minFrac)
% Behavior label for each imaging frame, same rule as ensembleByBehavior.m.
% Codes: 1 trueRest, 2 spontaneousWhisking, 3 transientRest, 4 motionNoPuff,
%        5 airpuff, 6 airpuffMotion, 0 = no clear label.
W = whos('-file', bf); vars = {W.name};
Cb = load(bf, 'category'); beh = Cb.category(:)';
if ismember('samplingRate', vars)
    Sr = load(bf, 'samplingRate'); Fs = Sr.samplingRate;
else
    Fs = numel(beh) / (len * tmpres);
end
durBeh = numel(beh) / Fs;

isRest = beh == 0;
restLen = zeros(size(beh));                     % samples since the start of this rest bout
for i = 1:numel(beh)
    if isRest(i)
        if i > 1 && isRest(i-1), restLen(i) = restLen(i-1) + 1; else, restLen(i) = 1; end
    end
end
trueRest = isRest & restLen > floor(trueRestSec * Fs);

code = zeros(size(beh));
code(trueRest)            = 1;
code(beh == 3)            = 2;
code(isRest & ~trueRest)  = 3;
code(beh == 1 | beh == 2) = 4;
code(beh == 4)            = 5;
code(beh == 5)            = 6;

isPuff = beh == 4 | beh == 5;                   % any motion in a puff 
pOn  = find(diff([0 isPuff]) == 1);
pOff = find(diff([isPuff 0]) == -1);
for p = 1:numel(pOn)
    w = pOn(p):pOff(p);
    if any(beh(w) == 5), code(w) = 6; else, code(w) = 5; end
end

frameCode = zeros(1, len);
for f = 1:len
    a = max(1, floor((f - 1) * tmpres * Fs) + 1);
    b = min(numel(beh), floor(f * tmpres * Fs));
    if b < a, continue; end
    seg = code(a:b);
    [m, frq] = mode(seg);
    if m > 0 && frq / numel(seg) >= minFrac, frameCode(f) = m; end
end
end
