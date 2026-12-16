% ===== EQUAL-COUNT DOWNSAMPLING (full version) =====
nRep = 30;                % final run; use 5 for a quick test
rng(7);                   % record the seed
ref  = fluxr1hi;
slog = @(x) sign(x).*log1p(abs(x));

% ---- Preflight: constraint lists must be numeric vectors or cell arrays of names ----
chk = {onreactionsS0_r, offreactionsS0_r, onreactionsS6g_r, offreactionsS6b_r};
for i = 1:numel(chk)
    assert(isnumeric(chk{i}) || iscell(chk{i}), ...
        'Constraint list %d is a %s; it must be numeric or a cell array.', i, class(chk{i}));
end

% ---- Conditions: name, ON list, OFF list, real full-constraint flux ----
condDefs = {
 'S0',      onreactionsS0_r,  offreactionsS0_r,  fluxr10;
 'S1',      onreactionsS1_r,  offreactionsS1_r,  fluxr11;
 'S2',      onreactionsS2_r,  offreactionsS2_r,  fluxr12;
 'S3',      onreactionsS3_r,  offreactionsS3_r,  fluxr13;
 'S4',      onreactionsS4_r,  offreactionsS4_r,  fluxr14;
 'S5',      onreactionsS5_r,  offreactionsS5_r,  fluxr15;
 'S6',      onreactionsS6_r,  offreactionsS6_r,  fluxr16a;
 'S6 good', onreactionsS6g_r, offreactionsS6g_r, fluxr16g;
 'S6 bad',  onreactionsS6b_r, offreactionsS6b_r, fluxr16b };
allNames = condDefs(:,1)';
nTot = cellfun(@numel,condDefs(:,2))' + cellfun(@numel,condDefs(:,3))';
disp(table(allNames', nTot', 'VariableNames',{'Condition','TotalConstraints'}))

% ---- Comparison sets ----
% targetOverride: [] = use the smallest member's real count
setName        = {'Stages_405',  'Stages_300',  'S6_good_vs_bad'};
setMembers     = {{'S0','S1','S2','S3','S4','S5','S6'}, ...
                  {'S0','S1','S2','S3','S4','S5','S6'}, ...
                  {'S6 good','S6 bad'}};
targetOverride = {[], 300, []};
refCond        = {'S6','S6','S6 good'};     % condition used in the "farther than" comparison

Res = struct();
for q = 1:numel(setName)
    mem    = setMembers{q};  nM = numel(mem);
    memIdx = cellfun(@(s) find(strcmp(allNames,s)), mem);
    target = min(nTot(memIdx));
    if ~isempty(targetOverride{q}), target = targetOverride{q}; end
    fprintf('\n=== Set "%s": common target = %d constraints ===\n', setName{q}, target);

    dSl = nan(nRep,nM);  dEu = nan(nRep,nM);  dRh = nan(nRep,nM);
    nOnK = nan(1,nM);    nOffK = nan(1,nM);

    for m = 1:nM
        ci  = memIdx(m);
        on  = condDefs{ci,2};  on  = on(:);
        off = condDefs{ci,3};  off = off(:);
        tm  = numel(on) + numel(off);

        if tm <= target
            reps = 1;                                     % already at/below target: deterministic
            nOnK(m) = numel(on);  nOffK(m) = numel(off);
        else
            reps = nRep;
            nOnK(m)  = round(target * numel(on)/tm);      % keep the ON/OFF mix
            nOnK(m)  = min(nOnK(m), numel(on));
            nOffK(m) = min(target - nOnK(m), numel(off));
        end

        for r = 1:reps
            if tm <= target
                onK = on;  offK = off;
            else
                onK  = on(randperm(numel(on),  nOnK(m)));
                offK = off(randperm(numel(off), nOffK(m)));
            end
            try
                x = constrain_flux_regulation_inconsistencies_V2(model0, onK, offK, ...
                        u_kappa, u_rho, [],[],[], minfluxflag);
                nz = (x~=0)|(ref~=0);                     % reactions nonzero in either model
                dSl(r,m) = norm(slog(x) - slog(ref));
                dEu(r,m) = norm(x - ref);
                dRh(r,m) = corr(x(nz), ref(nz), 'Type','Spearman');
            catch ME
                warning('%s rep %d failed: %s', mem{m}, r, ME.message);
            end
        end
        if reps == 1                                      % copy deterministic value to all reps
            dSl(:,m) = dSl(1,m);  dEu(:,m) = dEu(1,m);  dRh(:,m) = dRh(1,m);
        end
        fprintf('%-8s kept ON/OFF = %d/%d (of %d/%d) | slog dist %.2f +/- %.2f (%s)\n', ...
            mem{m}, nOnK(m), nOffK(m), numel(on), numel(off), ...
            mean(dSl(:,m),'omitnan'), std(dSl(:,m),'omitnan'), datestr(now,'HH:MM'));
        save(sprintf('downsample_%s_checkpoint.mat',setName{q}),'dSl','dEu','dRh','mem','target','nRep');
    end
    Res.(setName{q}) = struct('mem',{mem},'target',target,'dSl',dSl,'dEu',dEu,'dRh',dRh, ...
                              'nOnK',nOnK,'nOffK',nOffK,'memIdx',memIdx,'ref',refCond{q});
end
save('downsample_equal_count_final.mat','Res','nRep');

%% ===== SUMMARY =====
for q = 1:numel(setName)
    R = Res.(setName{q});  nM = numel(R.mem);
    realSl = arrayfun(@(i) norm(slog(condDefs{i,4}) - slog(ref)), R.memIdx);
    T = table(R.mem', nTot(R.memIdx)', realSl', mean(R.dSl)', std(R.dSl)', ...
              mean(R.dEu)', mean(R.dRh)', ...
              'VariableNames',{'Condition','RealConstraints','SlogDist_full','SlogDist_equal_mean', ...
                               'SlogDist_equal_SD','EuclidRaw_equal_mean','SpearmanRho_equal_mean'});
    fprintf('\n--- %s (target = %d) ---\n', setName{q}, R.target);
    disp(T)
    writetable(T, sprintf('output/downsample_%s_summary.csv', setName{q}));

    [~,o]  = sort(mean(R.dSl));
    fprintf('Order at equal count, closest first (slog): %s\n', strjoin(R.mem(o),' < '));
    [~,o2] = sort(mean(R.dRh),'descend');
    fprintf('Order at equal count, highest Spearman first: %s\n', strjoin(R.mem(o2),' > '));

    ci = find(strcmp(R.mem, R.ref));
    for m = 1:nM
        if m == ci, continue, end
        fprintf('P(%s farther than %s) = %.2f | gap = %+.2f slog units (SD of %s = %.2f)\n', ...
            R.mem{m}, R.mem{ci}, mean(R.dSl(:,m) > R.dSl(:,ci)), ...
            mean(R.dSl(:,m)) - mean(R.dSl(:,ci)), R.mem{m}, std(R.dSl(:,m)));
    end
end

%% ===== FIGURE =====
nS = numel(setName);
figure('Position',[100 100 420*nS 400],'Color','w');
tl = tiledlayout(1,nS,'TileSpacing','compact');
for q = 1:nS
    R = Res.(setName{q});  nM = numel(R.mem);
    realSl = arrayfun(@(i) norm(slog(condDefs{i,4}) - slog(ref)), R.memIdx);
    nexttile; hold on
    errorbar(1:nM, mean(R.dSl), std(R.dSl), 'o-','LineWidth',1.4,'MarkerFaceColor','b');
    plot(1:nM, realSl, 'kx','MarkerSize',9,'LineWidth',1.5);
    set(gca,'XTick',1:nM,'XTickLabel',R.mem,'XLim',[0.5 nM+0.5]);
    ylabel('Distance to HI baseline (signed-log Euclidean)');
    title(sprintf('%s (n = %d constraints)', strrep(setName{q},'_',' '), R.target));
    if q == 1, legend({'Equal count (mean \pm SD)','Full constraint set'},'Location','best','Box','off'); end
end

%% ===== EXPORT DOWNSAMPLING RESULTS =====
load('downsample_equal_count_final.mat','Res');       % skip if Res is already in the workspace
setNames = fieldnames(Res);
f = 'output/downsample_equal_count_data.xlsx';

longRows = {};
for q = 1:numel(setNames)
    R = Res.(setNames{q});  nM = numel(R.mem);  nRep = size(R.dSl,1);

    % Wide tables (one column per condition, one row per resample)
    vn = matlab.lang.makeValidName(R.mem);
    writetable(array2table(R.dSl,'VariableNames',vn), f, 'Sheet',[setNames{q} '_slog']);
    writetable(array2table(R.dEu,'VariableNames',vn), f, 'Sheet',[setNames{q} '_raw']);
    writetable(array2table(R.dRh,'VariableNames',vn), f, 'Sheet',[setNames{q} '_spearman']);

    % Long table
    for m = 1:nM
        for r = 1:nRep
            longRows(end+1,:) = {setNames{q}, R.target, R.mem{m}, r, ...
                R.dSl(r,m), R.dEu(r,m), R.dRh(r,m), R.nOnK(m), R.nOffK(m)}; %#ok<SAGROW>
        end
    end
end
Long = cell2table(longRows,'VariableNames', ...
    {'Set','TargetConstraints','Condition','Resample','SlogDist','EuclidRaw','SpearmanRho','nON_kept','nOFF_kept'});
writetable(Long, f, 'Sheet','Long_all');
writetable(Long, 'output/downsample_equal_count_long.csv');

% The P(farther than reference) values, which were only printed
pRows = {};
for q = 1:numel(setNames)
    R = Res.(setNames{q});  ci = find(strcmp(R.mem, R.ref));
    for m = 1:numel(R.mem)
        if m == ci, continue, end
        pRows(end+1,:) = {setNames{q}, R.mem{m}, R.ref, ...
            mean(R.dSl(:,m) > R.dSl(:,ci)), ...
            mean(R.dSl(:,m)) - mean(R.dSl(:,ci)), std(R.dSl(:,m))}; %#ok<SAGROW>
    end
end
Ptbl = cell2table(pRows,'VariableNames', ...
    {'Set','Condition','vs_Reference','P_farther','MeanGap_slog','SD_condition'});
writetable(Ptbl, f, 'Sheet','P_farther_than_ref');

% Real (full-constraint) distances, for the "x" markers in the figure
ref = fluxr1hi; slog = @(x) sign(x).*log1p(abs(x));
fullRows = {};
fl = {fluxr10,fluxr11,fluxr12,fluxr13,fluxr14,fluxr15,fluxr16a,fluxr16g,fluxr16b};
nm = {'S0','S1','S2','S3','S4','S5','S6','S6 good','S6 bad'};
for i = 1:numel(nm)
    fullRows(end+1,:) = {nm{i}, norm(slog(fl{i})-slog(ref)), norm(fl{i}-ref)}; %#ok<SAGROW>
end
writetable(cell2table(fullRows,'VariableNames',{'Condition','SlogDist_full','EuclidRaw_full'}), ...
    f, 'Sheet','Full_constraint_distances');

%% ===== SUMMARY WITH SDs FOR ALL METRICS =====
load('downsample_equal_count_final.mat','Res');      % skip if Res is in the workspace
setNames = fieldnames(Res);
for q = 1:numel(setNames)
    R = Res.(setNames{q});
    nRep = size(R.dSl,1);
    T = table(R.mem', ...
        mean(R.dSl)', std(R.dSl)', ...
        mean(R.dEu)', std(R.dEu)', ...
        mean(R.dRh)', std(R.dRh)', ...
        'VariableNames',{'Condition','Slog_mean','Slog_SD','EuclidRaw_mean','EuclidRaw_SD', ...
                         'Spearman_mean','Spearman_SD'});
    T.Slog_SD(T.Slog_SD < 1e-10)           = 0;      % remove floating-point noise (e.g., 1.8e-15)
    T.EuclidRaw_SD(T.EuclidRaw_SD < 1e-10) = 0;
    T.Spearman_SD(T.Spearman_SD < 1e-10)   = 0;
    T.Resampled = (std(R.dSl)' > 0);                 % false = solved once (at or below target)
    fprintf('\n--- %s (target = %d, %d resamples) ---\n', setNames{q}, R.target, nRep);
    disp(T)
    writetable(T, sprintf('output/downsample_%s_summary_allSD.csv', setNames{q}));
end