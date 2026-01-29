% --- Parameters (set these appropriately) ---
rho_val = 1;
kappa_list = [1, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6];
nK = numel(kappa_list);


% place-holder inputs you already have
onreactions = onreactionsS6_r;      % from your workspace
offreactions = offreactionsS6_r;    % from your workspace
epsilon = ones(size(onreactions))*1e-3;
epsilon2 = zeros(size(offreactions)); % or your actual eps2
mode = 1;
minfluxflag = true;  % or false depending on use

results = struct();
results.kappa = kappa_list;
results.incons_on = nan(nK,1);
results.incons_off = nan(nK,1);
results.grate = nan(nK,1);
results.solverobj = nan(nK,1);
results.totalflux = nan(nK,1);

for i=1:nK
    kappa_vec = repmat(kappa_list(i), size(offreactions));
    rho_vec = repmat(rho_val, size(onreactions));
    [fluxstate_gurobi, grate, solverobj, inconsistencies, model_out] = ...
        constrain_flux_regulation_inconsistencies_V2(model0, onreactions, offreactions, kappa_vec, rho_vec, epsilon, epsilon2, mode, minfluxflag);

    results.incons_on(i) = inconsistencies.on;
    results.incons_off(i) = inconsistencies.off;
    results.grate(i) = grate;
    results.solverobj(i) = solverobj;
    if ~isnan(fluxstate_gurobi)
        % total absolute flux through active reactions (simple metric)
        results.totalflux(i) = sum(abs(fluxstate_gurobi));
    else
        results.totalflux(i) = NaN;
    end
    fprintf('kappa=%.1e -> on_incons=%g, off_incons=%g, grate=%g\n', kappa_list(i), results.incons_on(i), results.incons_off(i), grate);
end

% Plotting
figure;
subplot(2,1,1);
semilogx(results.kappa, results.incons_on, '-o', results.kappa, results.incons_off, '-o');
legend('ON inconsistencies','OFF inconsistencies'); xlabel('kappa'); ylabel('count'); grid on;
subplot(2,1,2);
yyaxis left; semilogx(results.kappa, results.totalflux, '-o'); ylabel('total |flux|');
yyaxis right; semilogx(results.kappa, results.solverobj, '-o'); ylabel('solver obj'); xlabel('kappa'); grid on;