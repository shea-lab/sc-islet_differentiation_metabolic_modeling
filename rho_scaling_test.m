% --- Parameters (set these appropriately) ---
kappa_val = 1e-3;  % Fixed kappa value
rho_list = [1, 10, 100, 1000, 10000, 100000];
nR = numel(rho_list);

% place-holder inputs you already have
onreactions = onreactionsS6_r; % from your workspace
offreactions = offreactionsS6_r; % from your workspace
epsilon = ones(size(onreactions))*1e-3;
epsilon2 = zeros(size(offreactions)); % or your actual eps2
mode = 1;
minfluxflag = true; % or false depending on use

results = struct();
results.rho = rho_list;
results.incons_on = nan(nR,1);
results.incons_off = nan(nR,1);
results.grate = nan(nR,1);
results.solverobj = nan(nR,1);
results.totalflux = nan(nR,1);

for i=1:nR
    kappa_vec = repmat(kappa_val, size(offreactions));
    rho_vec = repmat(rho_list(i), size(onreactions));
    
    [fluxstate_gurobi, grate, solverobj, inconsistencies, model_out] = ...
        constrain_flux_regulation_inconsistencies_V2(model0, onreactions, offreactions, ...
        kappa_vec, rho_vec, epsilon, epsilon2, mode, minfluxflag);
    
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
    
    fprintf('rho=%.1e -> on_incons=%g, off_incons=%g, grate=%g\n', ...
        rho_list(i), results.incons_on(i), results.incons_off(i), grate);
end

% Plotting
figure;
subplot(2,1,1);
semilogx(results.rho, results.incons_on, '-o', 'DisplayName', 'ON inconsistencies');
hold on;
semilogx(results.rho, results.incons_off, '-o', 'DisplayName', 'OFF inconsistencies');
legend('Location', 'best'); 
xlabel('rho'); 
ylabel('count'); 
title(sprintf('Inconsistencies vs rho (kappa = %.1e)', kappa_val));
grid on;

subplot(2,1,2);
yyaxis left; 
semilogx(results.rho, results.totalflux, '-o'); 
ylabel('total |flux|');
yyaxis right; 
semilogx(results.rho, results.solverobj, '-o'); 
ylabel('solver obj'); 
xlabel('rho'); 
title('Total Flux and Solver Objective vs rho');
grid on;

%% Test each ON reaction individually

kappa_vec = repmat(1e-3, size(offreactions));
blocked_reactions = {};
blocked_indices = [];

for i = 1:length(onreactions)
    % Try to activate just this one reaction with very high rho
    single_on = onreactions(i);
    single_epsilon = epsilon(i);
    
    [fluxstate, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(...
        model0, single_on, offreactions, kappa_vec, 100000, ...
        single_epsilon, epsilon2, mode, minfluxflag);
    
    % Find this reaction's flux in the solution
    rxn_idx = find(ismember(model0.rxns, onreactions{i}));
    
    if ~isnan(fluxstate) && abs(fluxstate(rxn_idx)) < single_epsilon
        blocked_reactions{end+1} = onreactions{i};
        blocked_indices(end+1) = i;
    end
    
    if mod(i, 50) == 0
        fprintf('Tested %d/%d reactions...\n', i, length(onreactions));
    end
end

fprintf('\nFound %d blocked reactions out of %d total ON reactions\n', ...
    length(blocked_reactions), length(onreactions));

% Display the blocked reactions
fprintf('\nBlocked reactions:\n');
for i = 1:length(blocked_reactions)
    fprintf('%d: %s\n', blocked_indices(i), blocked_reactions{i});
end

% Save to a variable for further analysis
blocked_rxns_list = blocked_reactions';