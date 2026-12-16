%% ===== PERTURBATION SCAN: ALL CONDITIONS =====
Fall6  = [fluxr16a fluxr16g fluxr16b fluxr1hi fluxr16Veh fluxr16WY];
rxnIdx = find(any(abs(Fall6) > 1e-6, 2));              % reactions active in at least one condition
objIdx = find(model0.c);
fprintf('Reactions scanned: %d of %d\n', numel(rxnIdx), numel(model0.rxns));

pc = { 'S6',  onreactionsS6_r,     offreactionsS6_r,     u_kappa,   u_rho,   fluxr16a;
       'S6g', onreactionsS6g_r,    offreactionsS6g_r,    u_kappa,   u_rho,   fluxr16g;
       'S6b', onreactionsS6b_r,    offreactionsS6b_r,    u_kappa,   u_rho,   fluxr16b;
       'HI',  onblank,             offblank,             kappahi,   rhohi,   fluxr1hi;
       'Veh', onreactionsS6_Veh_r, offreactionsS6_Veh_r, kappa_uni, rho_uni, fluxr16Veh;
       'WY',  onreactionsS6_WY_r,  offreactionsS6_WY_r,  kappa_uni, rho_uni, fluxr16WY };

if isempty(gcp('nocreate')), parpool; end              % start the pool once, outside the timing
for q = 1:size(pc,1)
    fn = sprintf('perturb_%s.mat', pc{q,1});
    if exist(fn,'file'), fprintf('%s already done, skipping\n', pc{q,1}); continue, end
    tic
    [fOn,fOff,aOn,aOff,sOn,sOff] = perturbFlux(model0, pc{q,2}, pc{q,3}, rxnIdx, pc{q,4}, pc{q,5}, minfluxflag);

    % baseline weighted objective for comparison
    [~,~,so0] = constrain_flux_regulation_inconsistencies_V2(model0, pc{q,2}, pc{q,3}, pc{q,4}, pc{q,5}, [],[],1, minfluxflag);
    base = pc{q,6};  atp0 = base(objIdx);
    save(fn, 'fOn','fOff','aOn','aOff','sOn','sOff','so0','rxnIdx','base','atp0');

    fprintf('%-3s %.1f min | failed ON %d, OFF %d | ATP loss median %.2g, max %.2g (ATP %.2f) | objective change max %.2g (baseline %.2f)\n', ...
        pc{q,1}, toc/60, sum(all(isnan(fOn))), sum(all(isnan(fOff))), ...
        median([atp0-aOn, atp0-aOff],'omitnan'), max([atp0-aOn, atp0-aOff]), atp0, ...
        max(abs([sOn sOff] - so0)), so0);
    clear fOn fOff aOn aOff sOn sOff
end

%% ===== PERTURBATION SCAN: REMAINING REACTIONS =====
nAll    = numel(model0.rxns);
rxnRest = setdiff((1:nAll)', rxnIdx(:));
fprintf('Remaining reactions: %d\n', numel(rxnRest));
chunk = 200;  K = numel(rxnRest);  nChunks = ceil(K/chunk);
if isempty(gcp('nocreate')), parpool; end

for q = 1:size(pc,1)
    nm = pc{q,1};  fn = sprintf('perturb_%s_rest.mat', nm);  tmp = sprintf('perturb_%s_rest_partial.mat', nm);
    if exist(fn,'file'), fprintf('%s rest already done\n', nm); continue, end
    fOn=[]; fOff=[]; aOn=[]; aOff=[]; sOn=[]; sOff=[]; startChunk = 1;
    if exist(tmp,'file')
        S = load(tmp); fOn=S.fOn; fOff=S.fOff; aOn=S.aOn; aOff=S.aOff; sOn=S.sOn; sOff=S.sOff; startChunk=S.nextChunk;
    end
    tCond = tic;
    for ch = startChunk:nChunks
        ids = rxnRest((ch-1)*chunk+1 : min(ch*chunk,K));
        [a1,b1,c1,d1,e1,f1] = perturbFlux(model0, pc{q,2}, pc{q,3}, ids, pc{q,4}, pc{q,5}, minfluxflag);
        fOn=[fOn a1]; fOff=[fOff b1]; aOn=[aOn c1]; aOff=[aOff d1]; sOn=[sOn e1]; sOff=[sOff f1]; %#ok<AGROW>
        nextChunk = ch+1;  save(tmp,'fOn','fOff','aOn','aOff','sOn','sOff','nextChunk');
        fprintf('[%d/%d] %-3s rest chunk %d/%d | ETA %.1f min\n', q, size(pc,1), nm, ch, nChunks, ...
            toc(tCond)/(ch-startChunk+1)*(nChunks-ch)/60);
    end
    rxnIdxRest = rxnRest;
    save(fn,'fOn','fOff','aOn','aOff','sOn','sOff','rxnIdxRest');  delete(tmp);
end

%% COMBINE PERTURBATION LISTS
for q = 1:size(pc,1)
    nm = pc{q,1};
    A = load(sprintf('perturb_%s.mat',nm));  B = load(sprintf('perturb_%s_rest.mat',nm));
    fOn=[A.fOn B.fOn]; fOff=[A.fOff B.fOff]; aOn=[A.aOn B.aOn]; aOff=[A.aOff B.aOff];
    sOn=[A.sOn B.sOn]; sOff=[A.sOff B.sOff];
    rxnIdx_all = [A.rxnIdx(:); B.rxnIdxRest(:)];
    so0=A.so0; base=A.base; atp0=A.atp0;
    rxnIdx = rxnIdx_all;                                  % column q <-> reaction rxnIdx(q)
    save(sprintf('perturb_%s_all.mat',nm),'fOn','fOff','aOn','aOff','sOn','sOff','so0','rxnIdx','base','atp0');
end
%% ===== REBUILD all_subsystems AND Msub =====
all_subsystems = unique(vertcat(model0.subSystems{:}));     % same definition as your subsystem script
nRxn = numel(model0.rxns);  nSub = numel(all_subsystems);
MemL = false(nRxn, nSub);
for j = 1:nRxn
    s = model0.subSystems{j};
    if ~iscell(s), s = {char(s)}; end
    MemL(j,:) = ismember(all_subsystems', s);
end
Msub = double(MemL);
fprintf('Subsystems: %d | reactions in >1 subsystem: %d | in none: %d\n', ...
    nSub, sum(sum(MemL,2)>1), sum(sum(MemL,2)==0));

%% ===== EXPORT PERTURBATION RESULTS TO SPREADSHEETS =====
nm = {'S6','S6g','S6b','HI','Veh','WY'};
if ~exist('output','dir'), mkdir('output'); end

% Required variables
assert(exist('Msub','var') && exist('all_subsystems','var'), 'Msub / all_subsystems not in workspace');
assert(size(Msub,1) == numel(model0.rxns), 'Msub rows (%d) do not match model0.rxns (%d)', ...
    size(Msub,1), numel(model0.rxns));

% Subsystem label per reaction, as a single string
subsStr = cellfun(@(s) strjoin(cellstr(string(s(:)')), ';'), model0.subSystems, 'UniformOutput', false);
Asum = @(F) Msub' * abs(F);                       % summed |flux| per subsystem

for i = 1:numel(nm)
    D = load(sprintf('perturb_%s_all.mat', nm{i}));
    K = numel(D.rxnIdx);
    r = D.rxnIdx(:);                              % reaction indices; column q of fOn/fOff <-> r(q)

    % Target reaction's own flux in its own perturbation
    tOn  = nan(K,1);  tOff = nan(K,1);
    for q = 1:K
        tOn(q)  = D.fOn(r(q), q);
        tOff(q) = D.fOff(r(q), q);
    end

    % Change from baseline, per perturbed solution
    dOn  = abs(D.fOn  - D.base);
    dOff = abs(D.fOff - D.base);

    nChgOn  = sum(dOn  > 1e-3, 1)';               % reactions changed by > 1e-3
    nChgOff = sum(dOff > 1e-3, 1)';
    maxOn   = max(dOn,  [], 1)';
    maxOff  = max(dOff, [], 1)';
    noopOn  = maxOn  < 1e-6;                      % perturbation changed nothing
    noopOff = maxOff < 1e-6;
    failOn  = all(isnan(D.fOn),  1)';             % failed solves
    failOff = all(isnan(D.fOff), 1)';

    T = table(model0.rxns(r), subsStr(r), D.base(r), tOn, tOff, ...
        D.aOn(:), D.aOff(:), D.sOn(:), D.sOff(:), ...
        nChgOn, nChgOff, maxOn, maxOff, noopOn, noopOff, failOn, failOff, ...
        'VariableNames', {'Reaction','Subsystem','Baseline','TargetFlux_ForcedON','TargetFlux_ForcedOFF', ...
        'ATP_ON','ATP_OFF','Objective_ON','Objective_OFF', ...
        'nRxnsChanged_ON','nRxnsChanged_OFF','MaxChange_ON','MaxChange_OFF', ...
        'NoOp_ON','NoOp_OFF','Failed_ON','Failed_OFF'});

    % Subsystem-level summary across all valid perturbed solutions (summed |flux|)
    P   = [D.fOn D.fOff];
    P   = P(:, ~any(isnan(P),1));
    A   = Asum(P);                                % subsystems x solutions
    A0  = Asum(D.base);                           % baseline subsystem sums, computed before indexing
    use = ~cellfun(@isempty, all_subsystems) & (any(A > 0, 2) | A0 > 0);

    S = table(all_subsystems(use), A0(use), median(A(use,:),2), min(A(use,:),[],2), max(A(use,:),[],2), ...
        'VariableNames', {'Subsystem','Baseline_sumAbsFlux','Perturbed_median','Perturbed_min','Perturbed_max'});

    % Metadata
    M = table({'Condition';'Reactions scanned';'Valid perturbed solutions';'Failed ON';'Failed OFF'; ...
               'No-op ON (%)';'No-op OFF (%)';'Baseline ATP flux';'Baseline weighted objective'}, ...
              {nm{i}; num2str(K); num2str(size(P,2)); num2str(sum(failOn)); num2str(sum(failOff)); ...
               num2str(100*mean(noopOn(~failOn)),'%.1f'); num2str(100*mean(noopOff(~failOff)),'%.1f'); ...
               num2str(D.atp0); num2str(D.so0)}, ...
              'VariableNames', {'Item','Value'});

    f = sprintf('output/perturbation_%s.xlsx', nm{i});
    if exist(f,'file'), delete(f); end            % avoid stale sheets from older runs
    writetable(T, f, 'Sheet','PerReaction');
    writetable(S, f, 'Sheet','SubsystemSummary');
    writetable(M, f, 'Sheet','Metadata');
    fprintf('%s written | %d reactions | %d valid solutions | no-op ON %.0f%%, OFF %.0f%%\n', ...
        f, K, size(P,2), 100*mean(noopOn(~failOn)), 100*mean(noopOff(~failOff)));
end