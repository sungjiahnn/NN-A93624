function P = lmePairwise(T, yName, randomPart, groupOrder, label)
% lmePairwise  Pairwise comparisons between the 4 groups in a linear mixed model
%   (Satterthwaite df), with Holm correction for the 6 comparisons. Use this alongside the genotype x lev
%   LME when the data are trials / sessions / FOVs nested in mice (Tukey HSD is not
%   defined for mixed models; Holm-adjusted contrasts are the usual equivalent).
%
%   P = lmePairwise(T, yName, randomPart, groupOrder, label)
%     T          : table with a 'group' column and the response yName
%     yName      : response, e.g. 'sigPeakPct'
%     randomPart : random-effects terms, e.g. '(1|mouseC) + (1|sessionC)'
%     groupOrder : e.g. {'WT','WT_lev','PS19','PS19_lev'}
%   P : groupA, groupB, difference (A - B), F, p (raw), p (Holm)

if nargin < 5, label = yName; end
T = T(~isnan(T.(yName)), :);
present = groupOrder(ismember(groupOrder, unique(cellstr(string(T.group)))));
T.grp4 = categorical(cellstr(string(T.group)), present);

% no intercept + full dummy coding -> one coefficient per group (= group mean)
lme = fitlme(T, sprintf('%s ~ -1 + grp4 + %s', yName, randomPart), 'DummyVarCoding', 'full');
b   = fixedEffects(lme);
nG  = numel(present);

pairs = nchoosek(1:nG, 2);
nP = size(pairs, 1);
dif = zeros(nP,1); F = zeros(nP,1); p = zeros(nP,1);
for k = 1:nP
    H = zeros(1, nG); H(pairs(k,1)) = 1; H(pairs(k,2)) = -1;
    [p(k), F(k)] = coefTest(lme, H, 0, 'DFMethod', 'satterthwaite');   % small-sample df
    dif(k) = H * b;
end

% Holm step-down adjustment
[ps, ord] = sort(p);
adj = min(1, cummax(ps .* (nP:-1:1)'));
pHolm = zeros(nP,1); pHolm(ord) = adj;

P = table(present(pairs(:,1))', present(pairs(:,2))', dif, F, p, pHolm, ...
    'VariableNames', {'groupA','groupB','diff_AminusB','F','p_raw','p_Holm'});
fprintf('--- %s: pairwise LME contrasts (%s), Satterthwaite df, Holm-corrected ---\n', label, randomPart);
disp(P)
end
