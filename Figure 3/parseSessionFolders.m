function meta = parseSessionFolders(root)
% parseSessionFolders  Find the subfolders of root (one level down) that contain
%   matlab.mat, read session info from the folder name, and return it as a table.
%   Folder names look like date_mouseID_genotype_lev_etc; the order after the date
%   does not matter.
%
%   meta columns: folderPath, folder, date, mouse, genotype, lev, group, file
%   - date     : first token
%   - genotype : the token 'WT' or 'PS19'
%   - lev      : true if a token is 'lev'
%   - mouse    : first token after the date that is not genotype / lev / depth (e.g. 205um)
%                e.g. 20260608_PS19_46M_205um -> 46M,  20260608_46M_PS19_lev -> 46M

d = dir(fullfile(root, '*', 'matlab.mat'));
n = numel(d);
if n == 0
    error('No matlab.mat found in the subfolders of %s.', root);
end

folderPath = {d.folder}'; file = fullfile({d.folder}, {d.name})';
folder = cell(n,1); date = cell(n,1); mouse = cell(n,1);
genotype = cell(n,1); lev = false(n,1);

for i = 1:n
    [~, folder{i}] = fileparts(d(i).folder);
    tok  = strsplit(folder{i}, '_');
    date{i} = tok{1};
    rest = tok(2:end);

    if any(strcmpi(rest, 'PS19')),   genotype{i} = 'PS19';
    elseif any(strcmpi(rest, 'WT')), genotype{i} = 'WT';
    else, genotype{i} = '?'; warning('Genotype not found: %s', folder{i});
    end
    lev(i) = any(strcmpi(rest, 'lev'));

    % tokens that are not the mouse ID: genotype, lev, imaging depth (e.g. 205um, 205um-5o)
    isKnown = ismember(lower(rest), {'wt','ps19','lev'}) | ...
              ~cellfun(@isempty, regexpi(rest, '^\d+(\.\d+)?um', 'once'));
    cand = rest(~isKnown);
    if isempty(cand), mouse{i} = '?'; warning('Mouse ID not found: %s', folder{i});
    else, mouse{i} = cand{1};
    end
end

group = genotype;
group(lev) = strcat(group(lev), '_lev');
meta = table(folderPath, folder, date, mouse, genotype, lev, group, file);
end
