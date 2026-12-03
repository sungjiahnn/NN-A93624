%% ===== pO2 and diameter: WT/PS19 x Saline/Lev x vessel class =====
% Sung Ji Ahn
%
% Design: genotype (WT, PS19) between subjects; treatment (Saline, Lev) within
% subject, a few days apart; vessel class (A, C, V) with several ROIs per mouse,
% mostly the same vessel measured under both treatments.
%
% Expected Excel columns:
%   date, mouse, genotype, file name, roi number, class,
%   saline diameter, saline pO2, lev pO2, pO2 ratio, lev diameter, diameter ratio
%
% Analyses:
%   1. Vessel-level LME, Satterthwaite df (primary):
%        pO2 ~ genotype * treatment * class + (1 + treatment|mouse) + (1|vessel)
%      Lev vs Saline within each genotype x class from contrasts on the same
%      model, Holm-corrected across the 6 cells. Set randomSlope for the random
%      slope term.
%   2. Vessel-level paired Wilcoxon per genotype x class, BH-FDR corrected.
%   3. Mouse-level: vessels averaged per mouse x class, then paired t-test and
%      signed-rank for Lev vs Saline, and Wilcoxon rank-sum for WT vs PS19.
%
% Figures 1-4: vessel level, paired dots and ratio boxplots for pO2 and diameter.
% Figures 5-6: the same paired plots at the mouse level.
% Tables and per-mouse source data are written to .csv when saveTables is true.

clear; clc; close all;

%% USER SETTINGS
filename = 'OxygenIVLevtreatment1.xlsx';  
alpha    = 0.05;               % significance threshold for annotation
saveTables = true;             % also save summary tables to .csv
pSource    = 'lme';            % p shown in Figs 5-6: 'lme' (LME contrast, Holm) or 'wilcoxon'
pCorrection = 'holm';          % only for pSource = 'wilcoxon': 'holm' or 'none'
randomSlope = true;            % LME: let each mouse have its own Lev effect, (1 + treatment|mouse)

% Load 
opts = detectImportOptions(filename, ...
    'Sheet', 'capillary 20 roi', ...
    'VariableNamingRule', 'preserve', ...
    'Range', 'A:L');    % columns A to L
T = readtable(filename, opts);
disp('Columns in file:'); disp(T.Properties.VariableNames);

% Reference columns by their original header names (with spaces)
mouse      = string(T.mouse);
genotype   = string(T.genotype);
vclass     = upper(string(T.class));            % A / C / V
salinePO2  = double(T.('saline_pO2'));
levPO2     = double(T.('Lev_pO2'));
salineDiam = double(T.('saline_diameter'));
levDiam    = double(T.('Lev_diameter'));
pO2Ratio   = double(T.('pO2 ratio'));
diamRatio  = double(T.('diameter ratio'));

% Ensure vessel class is a categorical with fixed order
vclass = categorical(vclass, {'A','C','V'});

% Derived quantities: absolute change (delta), percent change
dPO2   = levPO2  - salinePO2;
dDiam  = levDiam - salineDiam;
pctPO2 = 100*(levPO2  - salinePO2) ./ salinePO2;
pctDiam= 100*(levDiam - salineDiam) ./ salineDiam;

% Vessel ID: each Excel row is one vessel measured after saline and after Lev
vessel = mouse + "_v" + string((1:height(T))');

% Long-format table for LME (one row per vessel-treatment observation)
Tlong = table( ...
    [mouse; mouse], ...
    categorical([vessel; vessel]), ...
    categorical([genotype; genotype], {'WT','PS19'}), ...
    categorical([repmat("Saline", size(mouse)); repmat("Lev", size(mouse))], ...
                {'Saline','Lev'}), ...
    [vclass; vclass], ...
    [salinePO2; levPO2], ...
    [salineDiam; levDiam], ...
    'VariableNames', {'mouse','vessel','genotype','treatment','class','pO2','diameter'});
Tlong.mouse = categorical(Tlong.mouse);

Tlong = Tlong(~isnan(Tlong.pO2), :);

fprintf('Loaded %d vessel rows -> %d observations in long-format table.\n', ...
    height(T), height(Tlong));

% Descriptive summary 
% n mice and n vessels per genotype x class
G = findgroups(genotype, vclass);
[gt, cl] = grpstats(strings(size(G)), G, {@(x) genotype(find(G==G(1),1)), ...
                                          @(x) vclass(find(G==G(1),1))});
descRows = strings(0,1); nMice = []; nVessels = [];
medSal = []; iqrSal = []; medLev = []; iqrLev = []; medRatio = []; iqrRatio = [];
for gname = ["WT","PS19"]
    for cname = categorical({'A','C','V'}, {'A','C','V'})
        m = (genotype==gname) & (vclass==cname);
        if ~any(m), continue; end
        descRows(end+1,1) = sprintf('%s / %s', gname, cname);
        nMice(end+1,1)    = numel(unique(mouse(m)));
        nVessels(end+1,1) = nnz(m);
        medSal(end+1,1)   = median(salinePO2(m),'omitnan');
        iqrSal(end+1,1)   = iqr(salinePO2(m));
        medLev(end+1,1)   = median(levPO2(m),'omitnan');
        iqrLev(end+1,1)   = iqr(levPO2(m));
        medRatio(end+1,1) = median(pO2Ratio(m),'omitnan');
        iqrRatio(end+1,1) = iqr(pO2Ratio(m));
    end
end
descTable = table(descRows, nMice, nVessels, medSal, iqrSal, medLev, iqrLev, ...
    medRatio, iqrRatio, 'VariableNames', ...
    {'Group','nMice','nVessels','MedSaline','IQRSaline','MedLev','IQRLev', ...
     'MedRatio','IQRRatio'});
disp('== Descriptive summary =='); disp(descTable);

% 1. Primary: LME 
if randomSlope
    randomPart = '(1 + treatment|mouse) + (1|vessel)';
else
    randomPart = '(1|mouse) + (1|vessel)';
end
fprintf('\nRandom effects used: %s\n', randomPart);

fprintf('\n== Linear mixed-effects model (pO2) ==\n');
lmePO2 = fitlme(Tlong, ...
    ['pO2 ~ genotype * treatment * class + ' randomPart], ...
    'FitMethod','REML');
disp(lmePO2);
anovaPO2 = anova(lmePO2, 'DFMethod', 'satterthwaite');   
disp('ANOVA table for pO2 LME (Satterthwaite df):'); disp(anovaPO2);

TdiamLong = Tlong(~isnan(Tlong.diameter), :);
fprintf('\n== Linear mixed-effects model (diameter) ==\n');
lmeDiam = fitlme(TdiamLong, ...
    ['diameter ~ genotype * treatment * class + ' randomPart], ...
    'FitMethod','REML');
disp(lmeDiam);
anovaDiam = anova(lmeDiam, 'DFMethod', 'satterthwaite');
disp('ANOVA table for diameter LME (Satterthwaite df):'); disp(anovaDiam);

% Lev vs Saline within each genotype x class, from the pO2 LME (Holm across the 6)
cPO2  = levContrasts(Tlong, 'pO2', randomPart);
cDiam = levContrasts(Tlong, 'diameter', randomPart);
fprintf('\n== pO2 LME contrasts: Lev - Saline within genotype x class (Satterthwaite, Holm) ==\n');
disp(cPO2);
fprintf('\n== Diameter LME contrasts: Lev - Saline within genotype x class (Satterthwaite, Holm) ==\n');
disp(cDiam);
if saveTables
    writetable(cPO2,  'summary_LMEcontrasts_pO2.csv');
    writetable(cDiam, 'summary_LMEcontrasts_diameter.csv');
end

% 2. Confirmatory: paired Wilcoxon per subgroup
% Vessel-level pairing (each row of T is one vessel-pair)
subgroupTests = table('Size',[0 7], ...
    'VariableTypes',{'string','string','double','double','double','double','double'}, ...
    'VariableNames',{'Genotype','Class','n','MedSaline','MedLev','p_pO2','p_diam'});

for gname = ["WT","PS19"]
    for cname = categorical({'A','C','V'}, {'A','C','V'})
        m = (genotype==gname) & (vclass==cname);
        if nnz(m) < 2, continue; end
        pP = signrank(salinePO2(m), levPO2(m));   % 2-sided
        pD = signrank(salineDiam(m), levDiam(m));
        subgroupTests = [subgroupTests; ...
            {gname, string(cname), nnz(m), ...
             median(salinePO2(m),'omitnan'), median(levPO2(m),'omitnan'), pP, pD}];
    end
end

% FDR (Benjamini-Hochberg) across the pO2 tests
subgroupTests.q_pO2  = bh_fdr(subgroupTests.p_pO2);
subgroupTests.q_diam = bh_fdr(subgroupTests.p_diam);

fprintf('\n== Paired Wilcoxon (Lev vs Saline) within genotype x class ==\n');
disp(subgroupTests);

% 3. Mouse-level genotype comparison
% Aggregate per mouse x class (mean pO2 ratio and mean diameter ratio)
mkey = mouse + "_" + string(vclass);
[keys,~,ki] = unique(mkey);
perMouse = table();
perMouse.mouse    = strings(numel(keys),1);
perMouse.class    = categorical(strings(numel(keys),1), {'A','C','V'});
perMouse.genotype = strings(numel(keys),1);
perMouse.meanRatioPO2  = nan(numel(keys),1);
perMouse.meanRatioDiam = nan(numel(keys),1);
for i = 1:numel(keys)
    sel = (ki==i);
    perMouse.mouse(i)    = mouse(find(sel,1));
    perMouse.class(i)    = vclass(find(sel,1));
    perMouse.genotype(i) = genotype(find(sel,1));
    perMouse.meanRatioPO2(i)  = mean(pO2Ratio(sel),'omitnan');
    perMouse.meanRatioDiam(i) = mean(diamRatio(sel),'omitnan');
end

genoCompare = table('Size',[0 6], ...
    'VariableTypes',{'string','double','double','double','double','double'}, ...
    'VariableNames',{'Class','nWT','nPS19','p_pO2ratio','p_diamRatio','MedRatioWT_minus_PS19'});
for cname = categorical({'A','C','V'}, {'A','C','V'})
    w = perMouse(perMouse.class==cname & perMouse.genotype=="WT",   :);
    p = perMouse(perMouse.class==cname & perMouse.genotype=="PS19", :);
    if height(w)<2 || height(p)<2, continue; end
    pR = ranksum(w.meanRatioPO2, p.meanRatioPO2);
    pD = ranksum(w.meanRatioDiam, p.meanRatioDiam);
    genoCompare = [genoCompare; ...
        {string(cname), height(w), height(p), pR, pD, ...
         median(w.meanRatioPO2,'omitnan') - median(p.meanRatioPO2,'omitnan')}];
end
fprintf('\n== Mouse-level genotype comparison (Wilcoxon rank-sum on ratios) ==\n');
disp(genoCompare);

% Save tables
if saveTables
    writetable(descTable,     'summary_descriptive.csv');
    writetable(subgroupTests, 'summary_pairedWilcoxon.csv');
    writetable(genoCompare,   'summary_genotypeCompare.csv');
    disp('Saved: summary_descriptive.csv, summary_pairedWilcoxon.csv, summary_genotypeCompare.csv');
end

% Figure 1: paired connected-dots (pO2)
plotPairedDots(salinePO2, levPO2, genotype, vclass, 'pO2 (mmHg)', ...
               'pO2: paired Saline -> Lev by class', 'fig1_pO2_paired.fig');

%- Figure 2: pO2 ratio boxplot
plotRatioBox(pO2Ratio, genotype, vclass, mouse, 'pO2 ratio (Lev / Saline)', ...
             'pO2 ratio by genotype and class', 'fig2_pO2_ratio.fig');

% Figure 3: paired connected-dots (diameter)
plotPairedDots(salineDiam, levDiam, genotype, vclass, 'Diameter (\mum)', ...
               'Diameter: paired Saline -> Lev by class', 'fig3_diam_paired.fig');

% Figure 4: diameter ratio boxplot
plotRatioBox(diamRatio, genotype, vclass, mouse, 'Diameter ratio (Lev / Saline)', ...
             'Diameter ratio by genotype and class', 'fig4_diam_ratio.fig');

% Mouse-level paired tests 
% Unit = mouse: one saline value and one LEV value per mouse per vessel class
% (the mouse's vessels averaged). Paired t-test is the primary test; the signed-rank
% test is reported alongside as a distribution-free check.
holmFamily = 'genotype';   % 'genotype' = correct across A/C/V within each genotype; 'all' = all 6
wPO2  = mouseWilcoxon(salinePO2,  levPO2,  genotype, vclass, mouse, holmFamily);
wDiam = mouseWilcoxon(salineDiam, levDiam, genotype, vclass, mouse, holmFamily);
mouseMeans = exportMouseMeans(salinePO2, levPO2, salineDiam, levDiam, ...
                              genotype, vclass, mouse, 'SourceData_pO2_baseline_perMouse.csv');
disp(mouseMeans);
fprintf('\n== Mouse-level paired tests (Saline vs Lev), pO2 ==\n');   disp(wPO2);
fprintf('\n== Mouse-level paired tests (Saline vs Lev), diameter ==\n'); disp(wDiam);
fprintf('Holm family: %s\n', holmFamily);
if saveTables
    writetable(wPO2,  'summary_mousePaired_pO2.csv');
    writetable(wDiam, 'summary_mousePaired_diameter.csv');
end

% Figure 5: paired connected-dots (pO2)
% Each dot = one mouse (average across that mouse's vessels within a class),
% paired Saline -> Lev.
plotPairedDotsMouse(salinePO2, levPO2, genotype, vclass, mouse, 'pO2 (mmHg)', ...
    'pO2: paired Saline -> Lev by class (mouse-level)', 'fig5_pO2_paired_mouse.fig', wPO2, cPO2, pSource, pCorrection);

% Figure 6: paired connected-dots (diameter)
plotPairedDotsMouse(salineDiam, levDiam, genotype, vclass, mouse, 'Diameter (\mum)', ...
    'Diameter: paired Saline -> Lev by class (mouse-level)', 'fig6_diam_paired_mouse.fig', wDiam, cDiam, pSource, pCorrection);

disp('Done.');

%% ================================================================
function plotPairedDots(y1, y2, geno, cls, ylab, ttl, savename)
% Paired connected-dot plot: y1 (Saline) -> y2 (Lev), 3 class panels,
% colored by genotype.
    classes = categorical({'A','C','V'}, {'A','C','V'});
    colWT   = [0.20 0.44 0.84];
    colPS19 = [0.85 0.20 0.20];
    fig = figure('Position',[100 100 1200 420]);
    for k = 1:numel(classes)
        subplot(1,3,k); hold on; box on; grid on;
        cname = classes(k);
        for gname = ["WT","PS19"]
            m = (geno==gname) & (cls==cname);
            if ~any(m), continue; end
            if gname=="WT", c = colWT; xoff = -0.05; else, c = colPS19; xoff = 0.05; end
            % Draw each pair
            for i = find(m)'
                plot([1 2]+xoff, [y1(i) y2(i)], '-', 'Color',[c 0.35], ...
                    'LineWidth',1, 'HandleVisibility','off');
                plot([1 2]+xoff, [y1(i) y2(i)], 'o', 'Color', c, ...
                    'MarkerFaceColor', c, 'MarkerSize',4, ...
                    'HandleVisibility','off');
            end
            % Group medians as heavy line
            plot([1 2]+xoff, [median(y1(m),'omitnan') median(y2(m),'omitnan')], ...
                '-o', 'Color', c, 'LineWidth', 2.5, 'MarkerSize',7, ...
                'MarkerFaceColor','w', 'DisplayName', gname);
        end
        set(gca,'XTick',[1 2],'XTickLabel',{'Saline','Lev'},'XLim',[0.5 2.5]);
        ylabel(ylab); title(sprintf('Class %s', string(cname)));
        if k==1, legend('Location','best'); legend boxoff; end
    end
    sgtitle(ttl);
    set(fig,'Name', ttl, 'NumberTitle','off');
    savefig(fig, savename);
end

function plotPairedDotsMouse(y1, y2, geno, cls, mouse, ylab, ttl, savename, wTab, cTab, pSource, pCorrection)
% Mouse-level paired connected-dot plot.
% p values shown: pSource = 'lme'      -> LME contrast Lev vs Saline (cTab), Holm-corrected
%                 pSource = 'wilcoxon' -> mouse-level paired Wilcoxon (wTab), raw or Holm
% For each (mouse, class): average that mouse's vessel-level Saline values (y1)
% and Lev values (y2) into a single pair. Each dot = one mouse.
% 3 class panels (A / C / V), colored by genotype (WT blue, PS19 red).
    classes = categorical({'A','C','V'}, {'A','C','V'});
    colWT   = [0.20 0.44 0.84];
    colPS19 = [0.85 0.20 0.20];
    fig = figure('Position',[100 100 1200 420]);
    for k = 1:numel(classes)
        subplot(1,3,k); hold on; box on; grid on;
        cname = classes(k);
        for gname = ["WT","PS19"]
            if gname=="WT", c = colWT; xoff = -0.05; else, c = colPS19; xoff = 0.05; end
            % Get list of mice in this genotype x class
            gmask = (geno==gname) & (cls==cname);
            mice_here = unique(mouse(gmask));
            salVals = nan(numel(mice_here),1);
            levVals = nan(numel(mice_here),1);
            for i = 1:numel(mice_here)
                mid = mice_here(i);
                mmask = (mouse==mid) & gmask;
                if ~any(mmask), continue; end
                salVals(i) = mean(y1(mmask), 'omitnan');
                levVals(i) = mean(y2(mmask), 'omitnan');
            end
            keep = ~isnan(salVals) & ~isnan(levVals);
            salVals   = salVals(keep);
            levVals   = levVals(keep);
            mice_kept = mice_here(keep);

            % Draw each mouse pair (with mouse ID label)
            for i = 1:numel(salVals)
                plot([1 2]+xoff, [salVals(i) levVals(i)], '-', 'Color',[c 0.35], ...
                    'LineWidth',1, 'HandleVisibility','off');
                plot([1 2]+xoff, [salVals(i) levVals(i)], 'o', 'Color', c, ...
                    'MarkerFaceColor', c, 'MarkerSize',5, ...
                    'HandleVisibility','off');
                % Mouse ID label at the Lev side 
                text(2 + xoff + 0.05, levVals(i), string(mice_kept(i)), ...
                    'Color', c, 'FontSize', 7, 'Interpreter','none', ...
                    'HorizontalAlignment','left', 'VerticalAlignment','middle');
            end
            % Group medians 
            if numel(salVals) >= 1
                plot([1 2]+xoff, [median(salVals,'omitnan') median(levVals,'omitnan')], ...
                    '-o', 'Color', c, 'LineWidth', 2.5, 'MarkerSize',8, ...
                    'MarkerFaceColor','w', ...
                    'DisplayName', sprintf('%s (n=%d mice)', gname, numel(salVals)));
            end

            % Lev vs Saline p for this genotype x class (precomputed)
            if strcmpi(pSource, 'lme')
                r = cTab.Genotype == gname & cTab.Class == string(cname);
                if any(r), p = cTab.p_Holm(r); else, p = NaN; end
                lab = 'p_{Holm}';
            else
                r = wTab.Genotype == gname & wTab.Class == string(cname);
                if ~any(r), p = NaN;
                elseif strcmpi(pCorrection, 'holm'), p = wTab.p_Holm(r);
                else,                                p = wTab.p(r);
                end
                if strcmpi(pCorrection, 'holm'), lab = 'p_{Holm}'; else, lab = 'p'; end
            end
            if ~isnan(p)
                star = pToStars(p);
                yPos = max([salVals; levVals]) + 0.05*(max([salVals; levVals]) - min([salVals; levVals]) + eps);
                if gname == "WT", xTxt = 1 + xoff; else, xTxt = 2 + xoff; end
                text(xTxt, yPos, sprintf('%s\n%s %s=%.3g', gname, star, lab, p), ...
                    'HorizontalAlignment','center','FontSize',8, 'Color', c);
            end
        end
        set(gca,'XTick',[1 2],'XTickLabel',{'Saline','Lev'},'XLim',[0.5 2.5]);
        ylabel(ylab); title(sprintf('Class %s', string(cname)));
        if k==1, legend('Location','best'); legend boxoff; end
    end
    sgtitle(ttl);
    set(fig,'Name', ttl, 'NumberTitle','off');
    savefig(fig, savename);
end

function s = pToStars(p)
    if     p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = 'n.s.';
    end
end

function plotRatioBox(ratio, geno, cls, mouse, ylab, ttl, savename)
% Boxchart of ratio grouped by genotype, faceted by class, with dots and
% Wilcoxon rank-sum p-value (mouse-level aggregated) annotated on each panel.
    classes = categorical({'A','C','V'}, {'A','C','V'});
    colWT   = [0.20 0.44 0.84];
    colPS19 = [0.85 0.20 0.20];
    fig = figure('Position',[100 550 1000 460]);
    for k = 1:numel(classes)
        subplot(1,3,k); hold on; box on; grid on;
        cname = classes(k);
        vals = []; grp = [];
        for gname = ["WT","PS19"]
            m = (geno==gname) & (cls==cname);
            vals = [vals; ratio(m)];
            grp  = [grp;  repmat(gname, nnz(m), 1)];
        end
        gCat = categorical(grp, {'WT','PS19'});
        boxchart(gCat, vals, 'MarkerStyle','none', 'BoxFaceColor',[0.4 0.4 0.4]);
        % overlay individual points, jittered
        for gname = ["WT","PS19"]
            m = (geno==gname) & (cls==cname);
            if ~any(m), continue; end
            if gname=="WT", xj = 1 + (rand(nnz(m),1)-0.5)*0.15; c = colWT;
            else,           xj = 2 + (rand(nnz(m),1)-0.5)*0.15; c = colPS19;
            end
            plot(xj, ratio(m), 'o', 'Color', c, 'MarkerFaceColor', c, ...
                'MarkerSize', 5, 'HandleVisibility','off');
        end
        yline(1,':k','HandleVisibility','off');

        % Compute mouse-level Wilcoxon rank-sum (WT vs PS19) 
        wtMask = (geno=="WT")   & (cls==cname);
        psMask = (geno=="PS19") & (cls==cname);
        wtMouse = unique(mouse(wtMask));
        psMouse = unique(mouse(psMask));
        wtVals = arrayfun(@(id) mean(ratio(wtMask & mouse==id),'omitnan'), wtMouse);
        psVals = arrayfun(@(id) mean(ratio(psMask & mouse==id),'omitnan'), psMouse);
        wtVals = wtVals(~isnan(wtVals));
        psVals = psVals(~isnan(psVals));

        if numel(wtVals) >= 2 && numel(psVals) >= 2
            p = ranksum(wtVals, psVals);
            star = pToStars(p);
            % Draw bracket + p-value
            yl = ylim;
            yTop = yl(2);
            dy   = 0.08 * (yl(2) - yl(1));
            yBar = yTop + dy*0.4;
            plot([1 2], [yBar yBar], 'k-', 'LineWidth', 1.2);
            plot([1 1], [yBar-dy*0.15 yBar], 'k-', 'LineWidth', 1.2);
            plot([2 2], [yBar-dy*0.15 yBar], 'k-', 'LineWidth', 1.2);
            text(1.5, yBar + dy*0.15, ...
                sprintf('%s  p=%.3g\n(n_{WT}=%d, n_{PS19}=%d)', ...
                        star, p, numel(wtVals), numel(psVals)), ...
                'HorizontalAlignment','center','FontSize',9);
            ylim([yl(1), yBar + dy*0.9]);
        end

        ylabel(ylab); title(sprintf('Class %s', string(cname)));
    end
    sgtitle(ttl);
    set(fig,'Name', ttl, 'NumberTitle','off');
    savefig(fig, savename);
end

function q = bh_fdr(p)
% Benjamini-Hochberg FDR adjustment. Returns q-values in original order.
    p = p(:);
    valid = ~isnan(p);
    pv = p(valid);
    m  = numel(pv);
    [ps, si] = sort(pv);
    ranks = (1:m)';
    qs = ps .* m ./ ranks;
    % enforce monotonicity
    qs = flipud(cummin(flipud(qs)));
    qs = min(qs,1);
    qOut = nan(size(pv));
    qOut(si) = qs;
    q = nan(size(p));
    q(valid) = qOut;
end

function W = mouseWilcoxon(y1, y2, geno, cls, mouse, holmFamily)
% Paired tests (Saline vs Lev) on per-mouse means, for each genotype x class.
% Reports BOTH a paired t-test (mean difference with 95% CI) and the Wilcoxon
% signed-rank test. The signed-rank test has a floor: with n pairs the smallest
% possible two-sided p is 2/2^n (0.0625 for n = 5, 0.0156 for n = 7), so with
% these sample sizes it cannot stay significant after correction even when every
% mouse changes in the same direction
%
% holmFamily: 'all'      Holm across all 6 genotype x class tests
%             'genotype' Holm across the 3 classes within each genotype (default;
%                        treats "does LEV act in PS19" and "in WT" as separate questions)
    if nargin < 6 || isempty(holmFamily), holmFamily = 'genotype'; end
    Genotype = strings(0,1); Class = strings(0,1); nMice = [];
    medSal = []; medLev = []; meanDiff = []; ciLow = []; ciHigh = [];
    tStat = []; df = []; p_t = []; p = [];
    for gname = ["WT","PS19"]
        for cname = categorical({'A','C','V'}, {'A','C','V'})
            gmask = (geno==gname) & (cls==cname);
            ids = unique(mouse(gmask));
            sv = arrayfun(@(id) mean(y1(gmask & mouse==id), 'omitnan'), ids);
            lv = arrayfun(@(id) mean(y2(gmask & mouse==id), 'omitnan'), ids);
            ok = ~isnan(sv) & ~isnan(lv); sv = sv(ok); lv = lv(ok);
            Genotype(end+1,1) = gname; Class(end+1,1) = string(cname);
            nMice(end+1,1) = numel(sv);
            medSal(end+1,1) = median(sv); medLev(end+1,1) = median(lv);
            d = lv - sv;                                   % Lev - Saline, one value per mouse
            if numel(d) >= 2
                [~, pt, ci, st] = ttest(d);
                meanDiff(end+1,1) = mean(d); ciLow(end+1,1) = ci(1); ciHigh(end+1,1) = ci(2);
                tStat(end+1,1) = st.tstat; df(end+1,1) = st.df; p_t(end+1,1) = pt;
                p(end+1,1) = signrank(sv, lv);
            else
                meanDiff(end+1,1) = NaN; ciLow(end+1,1) = NaN; ciHigh(end+1,1) = NaN;
                tStat(end+1,1) = NaN; df(end+1,1) = NaN; p_t(end+1,1) = NaN; p(end+1,1) = NaN;
            end
        end
    end
    switch lower(holmFamily)
        case 'all'
            p_t_Holm = holmAdjust(p_t); p_Holm = holmAdjust(p);
        case 'genotype'
            p_t_Holm = nan(size(p_t)); p_Holm = nan(size(p));
            for gname = ["WT","PS19"]
                k = Genotype == gname;
                p_t_Holm(k) = holmAdjust(p_t(k));
                p_Holm(k)   = holmAdjust(p(k));
            end
        otherwise
            error('holmFamily must be ''all'' or ''genotype''.');
    end
    W = table(Genotype, Class, nMice, medSal, medLev, meanDiff, ciLow, ciHigh, ...
        tStat, df, p_t, p_t_Holm, p, p_Holm);
    W.Properties.VariableNames{'p_t'}      = 'p_pairedT';
    W.Properties.VariableNames{'p_t_Holm'} = 'p_pairedT_Holm';
    W.Properties.VariableNames{'p'}        = 'p_signrank';
    W.Properties.VariableNames{'p_Holm'}   = 'p_signrank_Holm';
end

function C = levContrasts(Tlong, yName, randomPart)
    T = Tlong(~isnan(Tlong.(yName)), :);
    T.cell = categorical(string(T.genotype) + "_" + string(T.class) + "_" + string(T.treatment));
    lme = fitlme(T, sprintf('%s ~ -1 + cell + %s', yName, randomPart), ...
        'DummyVarCoding', 'full', 'FitMethod', 'REML');
    names = string(lme.CoefficientNames);
    b = fixedEffects(lme);
    Genotype = strings(0,1); Class = strings(0,1); diff_LevMinusSal = []; F = []; p = [];
    for gname = ["WT","PS19"]
        for cname = ["A","C","V"]
            iS = find(names == "cell_" + gname + "_" + cname + "_Saline");
            iL = find(names == "cell_" + gname + "_" + cname + "_Lev");
            if isempty(iS) || isempty(iL), continue; end
            H = zeros(1, numel(b)); H(iL) = 1; H(iS) = -1;
            [pk, Fk] = coefTest(lme, H, 0, 'DFMethod', 'satterthwaite');
            Genotype(end+1,1) = gname; Class(end+1,1) = cname;
            diff_LevMinusSal(end+1,1) = H*b; F(end+1,1) = Fk; p(end+1,1) = pk;
        end
    end
    p_Holm = holmAdjust(p);
    C = table(Genotype, Class, diff_LevMinusSal, F, p, p_Holm);
end

function pa = holmAdjust(p)
% Holm step-down adjustment; NaN entries are ignored.
    pa = nan(size(p));
    v = find(~isnan(p));
    m = numel(v);
    if m == 0, return; end
    [ps, ord] = sort(p(v));
    adj = min(1, cummax(ps(:) .* (m:-1:1)'));
    pa(v(ord)) = adj;
end

function M = exportMouseMeans(salPO2, levPO2, salDiam, levDiam, geno, cls, mouse, fname)
% One row per mouse x vessel class: the per-mouse mean of that mouse's vessels,
% for saline and for Lev. 

    Genotype = strings(0,1); Class = strings(0,1); Mouse = strings(0,1);
    nVessels = []; sP = []; lP = []; sD = []; lD = [];

    for gname = ["WT","PS19"]
        for cname = categorical({'A','C','V'}, {'A','C','V'})
            gmask = (geno == gname) & (cls == cname);
            ids = unique(mouse(gmask));
            for i = 1:numel(ids)
                m = gmask & (mouse == ids(i));
                if ~any(m), continue; end
                Genotype(end+1,1) = gname;
                Class(end+1,1)    = string(cname);
                Mouse(end+1,1)    = ids(i);
                nVessels(end+1,1) = nnz(m);
                sP(end+1,1) = mean(salPO2(m),  'omitnan');
                lP(end+1,1) = mean(levPO2(m),  'omitnan');
                sD(end+1,1) = mean(salDiam(m), 'omitnan');
                lD(end+1,1) = mean(levDiam(m), 'omitnan');
            end
        end
    end

    M = table(Genotype, Class, Mouse, nVessels, sP, lP, sD, lD, ...
        'VariableNames', {'genotype','class','mouse','n_vessels', ...
        'saline_pO2_mmHg','lev_pO2_mmHg','saline_diameter_um','lev_diameter_um'});
    M.delta_pO2_mmHg      = M.lev_pO2_mmHg      - M.saline_pO2_mmHg;
    M.delta_diameter_um   = M.lev_diameter_um   - M.saline_diameter_um;

    writetable(M, fname);
    fprintf('\nSaved %s : %d mouse x class rows, %d mice\n', ...
            fname, height(M), numel(unique(M.mouse)));
end