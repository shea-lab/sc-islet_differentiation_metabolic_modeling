%% ===== THRESHOLD SENSITIVITY: STAGES S0-S6 ONLY (padj tightening) =====
lfcGrid  = [0.5 1 1.5 2 5];            % drop 0.5 if the min |log2FC| check shows files were pre-filtered
padjGrid = [0.01 0.005 0.001 0.0001];
padCol   = 'padj';
minCons  = 20;                         % below this many constrained reactions, mark the point unreliable

sweepConds = { 'S0',RECONddsgenesS0; 'S1',RECONddsgenesS1; 'S2',RECONddsgenesS2; ...
               'S3',RECONddsgenesS3; 'S4',RECONddsgenesS4; 'S5',RECONddsgenesS5; ...
               'S6',RECONddsgenes };
existing = {fluxr10, fluxr11, fluxr12, fluxr13, fluxr14, fluxr15, fluxr16a};
cn = sweepConds(:,1)';
nL = numel(lfcGrid); nP = numel(padjGrid); nC = size(sweepConds,1);
nRxn = numel(model0.rxns);

fluxStore = nan(nRxn, nL, nP, nC);
nOnS = nan(nL,nP,nC); nOffS = nan(nL,nP,nC); nGenePadj = nan(nL,nP,nC);
nUpS = nan(nL,nP,nC); nDownS = nan(nL,nP,nC);

for a = 1:nL
  for b = 1:nP
    for c = 1:nC
      try
        T = sweepConds{c,2};
        T = T(T.(padCol) <= padjGrid(b), :);          % <= so the 0.01 point matches your originals
       nGenePadj(a,b,c) = height(T);
        [f, onR, offR, nUp, nDown] = runGroup(T, model0, recongeneids, lfcGrid(a), ...
                                                    u_kappa, u_rho, minfluxflag);
        nOnS(a,b,c) = numel(onR); nOffS(a,b,c) = numel(offR);
        nUpS(a,b,c) = nUp;        nDownS(a,b,c) = nDown;
        if numel(onR) + numel(offR) >= minCons
            fluxStore(:,a,b,c) = f;                   % otherwise stays NaN (guard)
        end
      catch ME
        warning('lfc=%g padj=%g %s failed: %s', lfcGrid(a), padjGrid(b), cn{c}, ME.message);
      end
    end
    fprintf('done lfc=%g padj=%g (%s)\n', lfcGrid(a), padjGrid(b), datestr(now,'HH:MM'));
    save('threshold_sweep_stages_checkpoint.mat','fluxStore','nOnS','nOffS','nGenePadj','nUpS','nDownS','lfcGrid','padjGrid','cn');
  end
end
save('threshold_sweep_stages_final.mat','fluxStore','nOnS','nOffS','nGenePadj','nUpS','nDownS','lfcGrid','padjGrid','cn');

%% Sanity check: baseline (lfc=1, padj=0.01) must reproduce your existing fluxes
iA = find(lfcGrid==1); iB = find(padjGrid==0.01);
for c = 1:nC
    fprintf('%-4s baseline max|flux diff| = %.3g\n', cn{c}, ...
        max(abs(fluxStore(:,iA,iB,c) - existing{c})));
end

%% Constraint counts (should fall as padj tightens and lfc rises)
for c = 1:nC
    fprintf('%s ON+OFF at lfc=1 across padj %s: %s\n', cn{c}, mat2str(padjGrid), ...
        mat2str(squeeze(nOnS(iA,:,c) + nOffS(iA,:,c))'));
end

%% Metrics at each grid point (reference = unconstrained HI)
ref = fluxr1hi; slog = @(x) sign(x).*log1p(abs(x));
Draw = nan(nL,nP,nC); Dslog = Draw; Rsp = Draw;
for a=1:nL, for b=1:nP, for c=1:nC
    x = fluxStore(:,a,b,c);
    if any(isnan(x)), continue, end
    nz = (x~=0)|(ref~=0);
    Draw(a,b,c)  = norm(x - ref);
    Dslog(a,b,c) = norm(slog(x) - slog(ref));
    Rsp(a,b,c)   = corr(x(nz), ref(nz), 'Type','Spearman');   % similarity: higher = closer
end, end, end

%% Summary table: one row per grid point
dBase = squeeze(Dslog(iA,iB,:));             % baseline stage distances (7x1)
rows = {};
for a=1:nL, for b=1:nP
    dS = squeeze(Dslog(a,b,:));
    nConS = squeeze(nOnS(a,b,:) + nOffS(a,b,:));
    if any(isnan(dS))
        closest = 'excluded'; farthest = 'excluded'; rhoBase = NaN; rhoTrend = NaN;
    else
        [~,i1] = min(dS); [~,i2] = max(dS);
        closest = cn{i1}; farthest = cn{i2};
        rhoBase  = corr(dS, dBase, 'Type','Spearman');       % ordering vs baseline thresholds
        rhoTrend = corr((1:nC)', dS, 'Type','Spearman');     % stage order vs distance
    end
    rows(end+1,:) = {lfcGrid(a), padjGrid(b), closest, farthest, rhoBase, rhoTrend, ...
        nConS(1), nConS(6), nConS(7), sum(isnan(dS))}; %#ok<SAGROW>
end, end
Sens = cell2table(rows,'VariableNames',{'log2FC','padj','Closest','Farthest', ...
    'Order_rho_vs_baseline','StageTrend_rho','nCon_S0','nCon_S5','nCon_S6','nStagesExcluded'});
disp(Sens)
writetable(Sens,'output/threshold_sensitivity_stages_summary_v2.csv');

% Full per-stage table for the supplement
[A,B,C] = ndgrid(1:nL,1:nP,1:nC);
Full = table(lfcGrid(A(:))', padjGrid(B(:))', cn(C(:))', Draw(:), Dslog(:), Rsp(:), ...
    nUpS(:), nDownS(:), nOnS(:), nOffS(:), 'VariableNames', ...
    {'log2FC','padj','Stage','Euclid_raw','Euclid_slog','Spearman_nz', ...
     'nUpGenes','nDownGenes','nON_rxns','nOFF_rxns'});
writetable(Full,'output/threshold_sensitivity_stages_full_v2.csv');

%% Figure: distance by stage for each threshold combination
figure; hold on
cmap = lines(nL*nP); k = 0;
for a=1:nL, for b=1:nP
    k = k+1;
    plot(1:nC, squeeze(Dslog(a,b,:)), '-o', 'Color', cmap(k,:), ...
        'DisplayName', sprintf('|lfc|>%g, padj<=%g', lfcGrid(a), padjGrid(b)));
end, end
set(gca,'XTick',1:nC,'XTickLabel',cn); ylabel('Euclidean distance (slog) to HI baseline')

%% S6 rank (1 = closest), relative gap to the closest stage, and count-vs-distance correlation
rows = {};
for a = 1:nL, for b = 1:nP
    dS  = squeeze(Dslog(a,b,:));
    nCs = squeeze(nOnS(a,b,:) + nOffS(a,b,:));
    [~,ord] = sort(dS);
    rows(end+1,:) = {lfcGrid(a), padjGrid(b), find(ord==7), ...
        100*(dS(7)-min(dS))/min(dS), corr(nCs, dS, 'Type','Spearman')}; %#ok<SAGROW>
end, end
Rk = cell2table(rows,'VariableNames',{'log2FC','padj','S6_rank','S6_gap_pct','rho_constraints_vs_dist'});
disp(Rk)

%% Subsystem checks
frac = @(x) (Msub' * abs(x)) / sum(abs(x));
fHI = frac(fluxr1hi);
dBase6 = frac(fluxStore(:,iA,iB,7)) - fHI;
big = useSub & abs(dBase6) > 0.005;
for a=1:nL, for b=1:nP
    x = fluxStore(:,a,b,7); if any(isnan(x)), continue, end
    d = frac(x) - fHI;
    fprintf('lfc>%-4g padj<=%-6g  S6-vs-HI direction agrees for %.0f%% of %d subsystems\n', ...
        lfcGrid(a), padjGrid(b), 100*mean(sign(d(big))==sign(dBase6(big))), sum(big));
end, end

% Which subsystems no longer follow the trend from the baseline?

iA = find(lfcGrid==1); iB = find(padjGrid==0.01);
frac = @(x) (Msub' * abs(x)) / sum(abs(x));
fHI = frac(fluxr1hi);
dBase6 = frac(fluxStore(:,iA,iB,7)) - fHI;
big = useSub & abs(dBase6) > 0.005;
for a = 1:nL
  for b = [1 nP]                                   % loosest and tightest padj
    x = fluxStore(:,a,b,7); if any(isnan(x)), continue, end
    d = frac(x) - fHI;
    flip = big & sign(d) ~= sign(dBase6);
    fprintf('lfc>%g padj<=%g flips (%d): %s\n', lfcGrid(a), padjGrid(b), ...
        sum(flip), strjoin(all_subsystems(flip)', '; '));
  end
end

%% Plot generation for supplementary figures
Lsel = find(lfcGrid < 5);                     % exclude degenerate lfc = 5
iA = find(lfcGrid==1); iB = find(padjGrid==0.01);
stageCol = [0.5 0.5 0.5; 1 0.8 0; 0 0.7 0; 0.9 0 0; 0.8 0 0.8; 0 0.8 0.8; 0 0 1];
panelTag = @(ax,t) text(ax,-0.12,1.08,t,'Units','normalized','FontWeight','bold','FontSize',14);
diverge = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];

fig = figure('Position',[50 50 1800 1000],'Color','w');
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
title(tl,'Model parameter sensitivity','FontWeight','bold');

% S6-rank across Padj and log2FC
ax = nexttile; panelTag(ax,'A');
rk = nan(numel(Lsel),nP); gp = rk;
for a=1:numel(Lsel), for b=1:nP
    d = squeeze(Dslog(Lsel(a),b,:)); [~,o] = sort(d);
    rk(a,b) = find(o==7); gp(a,b) = 100*(d(7)-min(d))/min(d);
end, end
imagesc(rk); colormap(ax,flipud(parula(7))); clim([0.5 7.5]);
cb = colorbar; cb.Label.String = 'Rank of S6 (1 = closest to HI)'; cb.Ticks = 1:7;
set(ax,'YDir','normal','XTick',1:nP,'XTickLabel',string(padjGrid),'YTick',1:numel(Lsel),'YTickLabel',string(lfcGrid(Lsel)));
xlabel('Adjusted p-value cutoff (\leq)'); ylabel('|log2FC| cutoff');
for a=1:numel(Lsel), for b=1:nP
    text(b,a,sprintf('%d\n(%.0f%%)',rk(a,b),gp(a,b)),'HorizontalAlignment','center','FontSize',9);
end, end
ia = find(Lsel==iA); rectangle('Position',[iB-.5 ia-.5 1 1],'LineWidth',2.5,'EdgeColor','k');
title('DEG thresholds: S6 rank (% gap to closest)');

% Export data for replotting
lfcLbl  = strcat('lfc', string(lfcGrid(Lsel)));
padjLbl = strcat('padj', string(padjGrid));

rankTbl = array2table(rk, 'VariableNames', matlab.lang.makeValidName(padjLbl), 'RowNames', cellstr(lfcLbl));
gapTbl  = array2table(gp, 'VariableNames', matlab.lang.makeValidName(padjLbl), 'RowNames', cellstr(lfcLbl));

rowsL = {};
for a = 1:numel(Lsel), for b = 1:nP, for c = 1:nC
    rowsL(end+1,:) = {lfcGrid(Lsel(a)), padjGrid(b), cn{c}, Dslog(Lsel(a),b,c), ...
                      nOnS(Lsel(a),b,c) + nOffS(Lsel(a),b,c)}; %#ok<SAGROW>
end, end, end
distTbl = cell2table(rowsL, 'VariableNames', {'log2FC','padj','Stage','SlogEuclid_to_HI','nConstraints'});

f = 'output/PanelA_S6_rank_data.xlsx';
writetable(rankTbl, f, 'Sheet','S6_rank',         'WriteRowNames',true);
writetable(gapTbl,  f, 'Sheet','S6_gap_pct',      'WriteRowNames',true);
writetable(distTbl, f, 'Sheet','Distances_long');

% stage distance vs log2FC; error bars = range across padj
ax = nexttile; panelTag(ax,'B'); hold on
for c=1:nC
    m = nan(1,numel(Lsel)); lo = m; hi = m;
    for a=1:numel(Lsel)
        v = squeeze(Dslog(Lsel(a),:,c)); m(a) = mean(v); lo(a) = m(a)-min(v); hi(a) = max(v)-m(a);
    end
    errorbar(1:numel(Lsel), m, lo, hi, '-o','Color',stageCol(c,:),'LineWidth',1.3,'MarkerFaceColor',stageCol(c,:),'MarkerSize',4);
end
set(ax,'XTick',1:numel(Lsel),'XTickLabel',string(lfcGrid(Lsel)),'XLim',[0.5 numel(Lsel)+0.5]);
xlabel('|log2FC| cutoff'); ylabel('Distance to HI baseline (signed-log Euclidean)');
legend(cn,'Location','best','Box','off'); title('Stage distance (bars: range across padj)');

% constraint number vs distance
ax = nexttile; panelTag(ax,'C'); hold on
mk = {'o','s','^','d'}; h = gobjects(nC,1);
for c=1:nC, for a=1:numel(Lsel)
    n = squeeze(nOnS(Lsel(a),:,c) + nOffS(Lsel(a),:,c)); d = squeeze(Dslog(Lsel(a),:,c));
    s = scatter(n,d,40,stageCol(c,:),mk{min(a,4)},'filled','MarkerFaceAlpha',0.7);
    if a==1, h(c) = s; end
end, end
legend(h,cn,'Location','best','Box','off');
xlabel('Constrained reactions (ON + OFF)'); ylabel('Distance to HI baseline (signed-log Euclidean)');
title('Distance vs. constraint number (marker = log2FC)');

%% subsystem x threshold heatmap, flips marked 
ax = nexttile; panelTag(ax,'D');

% 1. Metric and parameters
Asum   = @(x) Msub' * abs(x);                    % summed |flux| per subsystem
aBase  = Asum(Fall);                             % baseline conditions (from Block 1)
rm     = max(aBase,[],2);                        % row max across stages + HI
aHI    = Asum(fluxr1hi);
valFn  = @(x) (Asum(x) - aHI) ./ rm;             % signed S6 - HI, scaled to subsystem max
dB     = valFn(fluxStore(:,iA,iB,7));            % baseline thresholds
minD    = 0.05;                                  % min baseline difference to judge a subsystem
tolFlip = 0.01;                                  % |value| below this counts as "no difference"

% 2. Columns 
cols = []; colLbl = {};
for a = Lsel, for b = [1 nP]                     % use b = 1:nP to show every padj
    if any(isnan(fluxStore(:,a,b,7))), continue, end
    cols(end+1,:) = [a b]; colLbl{end+1} = sprintf('%g | %g',lfcGrid(a),padjGrid(b)); %#ok<SAGROW>
end, end

% 3. Row selection: filtered set + key pathways
bigS = useSub & rm > 0 & abs(dB) > minD;
keyNames = {'Glycolysis/Gluconeogenesis','Citric Acid Cycle','Oxidative Phosphorylation', ...
            'Fructose and Mannose Metabolism','Pentose Phosphate Pathway'};   % match your exact names
keyIdx = find(ismember(all_subsystems, keyNames));
rowsI  = union(find(bigS), keyIdx(:));
[~,o]  = sort(dB(rowsI),'descend'); rowsI = rowsI(o);

% 4. Values
P = nan(numel(rowsI), size(cols,1));
for k = 1:size(cols,1)
    d = valFn(fluxStore(:,cols(k,1),cols(k,2),7));
    P(:,k) = d(rowsI);
end

% 5. Markers: reversals vs. lost differences
evalRow = abs(dB(rowsI)) > minD;                                       % judge only rows with a clear baseline difference
Flip = (sign(P) ~= sign(dB(rowsI))) & abs(P) > tolFlip & evalRow;      % sign reversal
Lost = (abs(P) <= tolFlip) & evalRow;                                  % difference disappears

% 6. Plot
mx = max(abs(P(:)));
imagesc(P); clim([-mx mx]); colormap(ax,diverge);
cb = colorbar; cb.Label.String = 'S6 minus HI, summed |flux| / subsystem max across stages';
set(ax,'YTick',1:numel(rowsI),'YTickLabel',all_subsystems(rowsI), ...
       'XTick',1:size(cols,1),'XTickLabel',colLbl,'FontSize',8);
xtickangle(60); xlabel('|log2FC| | padj'); hold on
[r,c] = find(Flip); plot(c,r,'kx','MarkerSize',7,'LineWidth',1.5);
[r,c] = find(Lost); plot(c,r,'ko','MarkerSize',7,'LineWidth',1.2);
title('Subsystem differences (x = reversal, o = difference lost)');

% 7. Printouts 
fprintf('\nSubsystems shown: %d (minD = %.3f, tolFlip = %.3f)\n', numel(rowsI), minD, tolFlip);
for k = 1:size(cols,1)
    fprintf('lfc>%-4g padj<=%-6g reversed: %s | lost: %s\n', ...
        lfcGrid(cols(k,1)), padjGrid(cols(k,2)), ...
        strjoin(all_subsystems(rowsI(Flip(:,k)))','; '), ...
        strjoin(all_subsystems(rowsI(Lost(:,k)))','; '));
end
FlipTbl = table(all_subsystems(rowsI), dB(rowsI), sum(Flip,2), sum(Lost,2), ...
    'VariableNames',{'Subsystem','BaselineDiff','nReversed','nLost'});
FlipTbl = sortrows(FlipTbl, {'nReversed','nLost'}, 'descend');
disp(FlipTbl(FlipTbl.nReversed > 0 | FlipTbl.nLost > 0, :))
writetable(FlipTbl,'output/subsystem_flip_summary.csv');

% 8. Additional exports for replotting
rowLbl = all_subsystems(rowsI);
colSafe = cellfun(@(s) ['lfc' strrep(strrep(s,' | ',' _padj'),' ','')], colLbl, 'UniformOutput', false);

valTbl  = array2table(P,            'VariableNames', matlab.lang.makeValidName(colSafe), 'RowNames', rowLbl);
flipTbl = array2table(double(Flip), 'VariableNames', matlab.lang.makeValidName(colSafe), 'RowNames', rowLbl);
lostTbl = array2table(double(Lost), 'VariableNames', matlab.lang.makeValidName(colSafe), 'RowNames', rowLbl);
baseTbl = table(rowLbl, dB(rowsI), 'VariableNames', {'Subsystem','BaselineDiff'});

f = 'output/PanelD_subsystem_heatmap_data.xlsx';
writetable(valTbl,  f, 'Sheet','Values_S6minusHI',   'WriteRowNames',true);
writetable(flipTbl, f, 'Sheet','Reversal_1=yes',     'WriteRowNames',true);
writetable(lostTbl, f, 'Sheet','DiffLost_1=yes',     'WriteRowNames',true);
writetable(baseTbl, f, 'Sheet','Baseline',           'WriteRowNames',false);

meta = table({'metric';'minD';'tolFlip';'color scale limit (+/-)';'S6 flux used'}, ...
             {'(S6 - HI summed |flux|) / subsystem max across stages and HI'; num2str(minD); num2str(tolFlip); num2str(mx); 'fluxr16a (confirm)'}, ...
             'VariableNames',{'Item','Value'});
writetable(meta, f, 'Sheet','Metadata');

%% Constraint number vs distance from HI

Lsel = find(lfcGrid < 5);
nCon = nOnS + nOffS;                       % [lfc x padj x stage]
iA = find(lfcGrid==1); iB = find(padjGrid==0.01);

% baseline, 7 stages 
n1 = squeeze(nCon(iA,iB,:));  d1 = squeeze(Dslog(iA,iB,:));
[rho1,p1] = corr(n1, d1, 'Type','Spearman');
fprintf('Opt 1 (baseline, n=7): rho=%.2f (p=%.3f)\n', rho1, p1);

% pooled 
N = []; D = []; S = [];
for c = 1:nC
    n = nCon(Lsel,:,c); d = Dslog(Lsel,:,c);
    ok = ~isnan(n) & ~isnan(d);
    N = [N; n(ok)]; D = [D; d(ok)]; S = [S; c*ones(sum(ok(:)),1)]; %#ok<AGROW>
end
rho2 = corr(N, D, 'Type','Spearman');
fprintf('Opt 2 (pooled, n=%d): rho=%.2f\n', numel(N), rho2);

% within-stage (center each stage's count and distance)
Nc = N; Dc = D;
for c = 1:nC
    m = S==c;  Nc(m) = N(m) - mean(N(m));  Dc(m) = D(m) - mean(D(m));
end
rho3 = corr(Nc, Dc, 'Type','Spearman');
fprintf('Opt 3 (within-stage, n=%d): rho=%.2f\n', numel(N), rho3);

% Uncertainty: bootstrap over STAGES (the real independent units)
rng(1); nB = 2000; b2 = nan(nB,1); b3 = nan(nB,1);
for k = 1:nB
    st = randi(nC, nC, 1);                         % resample stages with replacement
    idx = []; Nb = []; Db = [];
    for q = 1:numel(st)
        m = S==st(q);
        Nb = [Nb; N(m)]; Db = [Db; D(m)];            
        idx = [idx; q*ones(sum(m),1)];               
    end
    b2(k) = corr(Nb, Db, 'Type','Spearman');
    Nbc = Nb; Dbc = Db;
    for q = 1:numel(st)
        m = idx==q; Nbc(m) = Nb(m)-mean(Nb(m)); Dbc(m) = Db(m)-mean(Db(m));
    end
    b3(k) = corr(Nbc, Dbc, 'Type','Spearman');
end
fprintf('Opt 2 95%% CI: [%.2f, %.2f]\n', prctile(b2,[2.5 97.5]));
fprintf('Opt 3 95%% CI: [%.2f, %.2f]\n', prctile(b3,[2.5 97.5]));
