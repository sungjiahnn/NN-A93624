function T = traceReport(figFile, outDir)
% TRACEREPORT  Pull the raw XData/YData out of every line in a saved figure.
%
%   traceReport('tissuehypoxic.fig')
%   T = traceReport('tissuehypoxic.fig', '/path/to/output')
%
% Writes one CSV per axes: time in column 1, one column per line.
% Check the printed colour against the figure to tell WT from PS19.

if nargin < 2 || isempty(outDir), outDir = pwd; end

fh = openfig(figFile, 'invisible');
ax = findall(fh, 'Type', 'axes');
ax = flipud(ax(:));                   

% Order the panels left to right, then top to bottom
pos = cell2mat(arrayfun(@(a) a.Position(1:2), ax, 'UniformOutput', false));
[~, ord] = sortrows([-round(pos(:,2),3), pos(:,1)]);
ax = ax(ord);

T = {};
for k = 1:numel(ax)
    ln = findall(ax(k), 'Type', 'line');
    ln = flipud(ln(:));                   % back into drawing order
    if isempty(ln), continue; end

    fprintf('\n=== axes %d   title: %s\n', k, get(get(ax(k),'Title'), 'String'));
    fprintf('    xlabel: %s | ylabel: %s\n', ...
        get(get(ax(k),'XLabel'),'String'), get(get(ax(k),'YLabel'),'String'));

    x = ln(1).XData(:);
    tbl = table(x, 'VariableNames', {'x'});

    for i = 1:numel(ln)
        c  = ln(i).Color;
        nm = ln(i).DisplayName;
        if isempty(nm), nm = sprintf('line%d', i); end
        fprintf('    line %d: %-18s n=%4d  colour [%.2f %.2f %.2f]  style %s\n', ...
                i, nm, numel(ln(i).YData), c(1), c(2), c(3), ln(i).LineStyle);

        if numel(ln(i).XData) ~= numel(x) || any(abs(ln(i).XData(:) - x) > 1e-9)
            warning('line %d has different x values - saved in its own column pair', i);
            tbl.(matlab.lang.makeValidName(sprintf('%s_x', nm))) = ln(i).XData(:);
        end
        tbl.(matlab.lang.makeValidName(nm)) = ln(i).YData(:);
    end

    fn = fullfile(outDir, sprintf('traceValues_axes%d.csv', k));
    writetable(tbl, fn);
    fprintf('    -> %s\n', fn);
    T{end+1} = tbl; 
end

close(fh);
end