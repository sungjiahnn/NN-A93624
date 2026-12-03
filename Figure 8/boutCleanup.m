function m = boutCleanup(m, Fs, dropShortBouts)
% boutCleanup  Tidy a logical motion vector.
%   m = boutCleanup(m, Fs, dropShortBouts)
%   - Bouts separated by gaps < 0.5 s are merged. This is always done, because
%     duplicate video frames (displacement ~0) otherwise split one movement into
%     many fragments.
%   - If dropShortBouts is true, bouts shorter than 0.2 s are removed.

m = logical(m(:)');
maxGap = round(0.5 * Fs);
minLen = round(0.2 * Fs);

% merge short gaps
d = diff([0 m 0]); s = find(d == 1); e = find(d == -1) - 1;
for i = 1:numel(s)-1
    if s(i+1) - e(i) - 1 < maxGap
        m(e(i)+1 : s(i+1)-1) = true;
    end
end

% drop short bouts
if dropShortBouts
    d = diff([0 m 0]); s = find(d == 1); e = find(d == -1) - 1;
    for i = 1:numel(s)
        if e(i) - s(i) + 1 < minLen
            m(s(i):e(i)) = false;
        end
    end
end
end
