%% MIRROR-HI SENSITIVITY CHECK
mirrorNames = {'S0','S1','S2','S3','S4','S5','S6','S6 good','S6 bad'};
onL  = {onreactionsS0_r, onreactionsS1_r, onreactionsS2_r, onreactionsS3_r, ...
        onreactionsS4_r, onreactionsS5_r, onreactionsS6_r, onreactionsS6g_r, onreactionsS6b_r};
offL = {offreactionsS0_r, offreactionsS1_r, offreactionsS2_r, offreactionsS3_r, ...
        offreactionsS4_r, offreactionsS5_r, offreactionsS6_r, offreactionsS6g_r, offreactionsS6b_r};
fluxL = {fluxr10, fluxr11, fluxr12, fluxr13, fluxr14, fluxr15, fluxr16a, fluxr16g, fluxr16b};

nM = numel(mirrorNames);
fluxMirror = nan(numel(model0.rxns), nM);
for m = 1:nM
    fluxMirror(:,m) = constrain_flux_regulation_inconsistencies_V2(model0, ...
        offL{m}, onL{m}, u_kappa, u_rho, [],[],[], minfluxflag);   % ON/OFF swapped
end
save('mirror_fluxes.mat','fluxMirror','mirrorNames');

slog = @(x) sign(x).*log1p(abs(x));
dUnc = nan(nM,1); dMir = nan(nM,1); dMirSlog = nan(nM,1); dUncSlog = nan(nM,1);
nCon = nan(nM,1);
for m = 1:nM
    dUnc(m)     = norm(fluxL{m} - fluxr1hi);                   % original: stage vs unconstrained HI
    dMir(m)     = norm(fluxL{m} - fluxMirror(:,m));            % stage vs its mirror
    dUncSlog(m) = norm(slog(fluxL{m}) - slog(fluxr1hi));
    dMirSlog(m) = norm(slog(fluxL{m}) - slog(fluxMirror(:,m)));
    nCon(m)     = numel(onL{m}) + numel(offL{m});
end
disp(table(mirrorNames', nCon, dUnc, dMir, dUncSlog, dMirSlog, ...
    'VariableNames',{'Condition','Constraints','Dist_unconstrained','Dist_mirror', ...
                     'Dist_unconstrained_slog','Dist_mirror_slog'}))

% Does the stage ordering survive, and does the mirror just track constraint count?
st = 1:7;   % S0-S6 only
fprintf('Spearman(unconstrained vs mirror distance): %.2f\n', corr(dUnc(st), dMir(st), 'Type','Spearman'));
fprintf('Spearman(constraints vs mirror distance):   %.2f\n', corr(nCon(st), dMir(st), 'Type','Spearman'));
fprintf('Spearman(constraints vs unconstrained dist): %.2f\n', corr(nCon(st), dUnc(st), 'Type','Spearman'));

% Where does the unconstrained model sit between a stage and its mirror?
for m = 1:nM
    fprintf('%-8s d(stage,unc)=%.1f  d(unc,mirror)=%.1f  d(stage,mirror)=%.1f\n', ...
        mirrorNames{m}, dUnc(m), norm(fluxr1hi - fluxMirror(:,m)), dMir(m));
end