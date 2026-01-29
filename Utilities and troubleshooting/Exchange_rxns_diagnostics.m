%% Diagnostic - check exchange bounds

% Get all exchange reactions
exRxns = metabolicmodel.rxns(startsWith(metabolicmodel.rxns, 'EX_'));

% Extract their bounds
exBounds = zeros(length(exRxns), 2);
for i = 1:length(exRxns)
    idx = find(strcmp(metabolicmodel.rxns, exRxns{i}));
    exBounds(i, 1) = metabolicmodel.lb(idx);  % Lower bound
    exBounds(i, 2) = metabolicmodel.ub(idx);  % Upper bound
end

% Create table
exTable = table(exRxns, exBounds(:,1), exBounds(:,2), ...
    'VariableNames', {'Exchange', 'LowerBound', 'UpperBound'});

% Display
fprintf('\n=== ALL EXCHANGE REACTION BOUNDS ===\n');
disp(exTable);

exRxns = metabolicmodel.rxns(startsWith(metabolicmodel.rxns, 'EX_'));

% Extract their bounds
exBounds = zeros(length(exRxns), 2);
for i = 1:length(exRxns)
    idx = find(strcmp(metabolicmodel.rxns, exRxns{i}));
    exBounds(i, 1) = metabolicmodel.lb(idx);  % Lower bound
    exBounds(i, 2) = metabolicmodel.ub(idx);  % Upper bound
end



%% If we are interested in only non-zero bounds:

% Filter for non-zero lower bounds
nonzero_idx = exBounds(:,1) ~= 0;

% Create table with filtered data
exTable = table(exRxns(nonzero_idx), exBounds(nonzero_idx,1), exBounds(nonzero_idx,2), ...
    'VariableNames', {'Exchange', 'LowerBound', 'UpperBound'});

% Display
fprintf('\n=== EXCHANGE REACTIONS WITH NON-ZERO LOWER BOUNDS ===\n');
fprintf('Found %d exchange reactions with non-zero lower bounds:\n', height(exTable));
disp(exTable);


writetable(exTable, 'exchange_bounds_Nickles.csv');

%% Do we have ion exchanges in our model?
ion_list = {
    'EX_na1_e', 'EX_k_e', 'EX_cl_e', 'EX_ca2_e', 'EX_mg2_e', ...
    'EX_fe2_e', 'EX_fe3_e', 'EX_cu2_e', 'EX_zn2_e', 'EX_mn2_e', ...
    'EX_ni2_e', 'EX_mobd_e', 'EX_sel_e', 'EX_hco3_e', 'EX_pi_e', 'EX_so4_e'
};

fprintf('Ion exchanges in RECON1:\n');
for i = 1:length(ion_list)
    if ismember(ion_list{i}, model0.rxns)
        fprintf('  ✓ %s\n', ion_list{i});
    else
        fprintf('  ✗ %s (not in model)\n', ion_list{i});
    end
end

exRxns = metabolicmodel.rxns(startsWith(metabolicmodel.rxns, 'EX_'));

% Extract their bounds
exBounds = zeros(length(exRxns), 2);
for i = 1:length(exRxns)
    idx = find(strcmp(metabolicmodel.rxns, exRxns{i}));
    exBounds(i, 1) = metabolicmodel.lb(idx);  % Lower bound
    exBounds(i, 2) = metabolicmodel.ub(idx);  % Upper bound
end