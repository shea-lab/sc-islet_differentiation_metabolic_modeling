%%Testing and diagnostics for the flux model

[sorted_flux, idx] = sort(abs(fluxr16a), 'descend');
fprintf('\nTop 20 reactions by flux:\n');
for i = 1:20
    fprintf('%s: %.2f\n', model0.rxns{idx(i)}, fluxr16a(idx(i)));
end
%% Check the bounds for ATPs4m
atp_idx = find(strcmp(model0.rxns, 'ATPS4m'));
fprintf('Current ATPS4m bounds: [%.2f, %.2f]\n', model0.lb(atp_idx), model0.ub(atp_idx));

%% Check that data is in correct format
% Check what your gene lists actually contain
disp('onreactionsS6 class:')
disp(class(onreactionsS6))
disp('First few entries:')
disp(onreactionsS6(1:5))

disp('offreactionsS6 class:')
disp(class(offreactionsS6))
disp('First few entries:')
disp(offreactionsS6(1:5))

% Also check model genes format
disp('model0.genes class:')
disp(class(model0.genes))
disp('First few model genes:')
disp(model0.genes(1:5))

%Do my list of on and off genes actually exist in the model?
validOnGenes = intersect(onreactionsS6, model0.genes);
validOffGenes = intersect(offreactionsS6, model0.genes);

fprintf('Original on genes: %d, Valid in model: %d\n', length(onreactionsS6), length(validOnGenes));
fprintf('Original off genes: %d, Valid in model: %d\n', length(offreactionsS6), length(validOffGenes));

%% Debugging deleteModelGenes that's used in constrain_flux_regulation

% Test with a small subset first
testGenes = onreactionsS6(1:min(500, length(onreactionsS6)));

try
    [~, ~, testReactions, ~] = deleteModelGenes(model0, testGenes);
    disp('deleteModelGenes works fine with subset')
    disp(testReactions)
catch ME
    disp('Error with deleteModelGenes:')
    disp(ME.message)
    disp('Problem genes:')
    disp(testGenes)
end

%% Check for hidden characters or formatting
% Check for hidden characters
fprintf('First gene ID length: %d\n', length(onreactionsS6{1}));
fprintf('First gene ID as double: ');
disp(double(onreactionsS6{1}))

% Clean the gene IDs
onreactionsS6_clean = strtrim(onreactionsS6);  % Remove whitespace
offreactionsS6_clean = strtrim(offreactionsS6);

% Check for any non-standard characters
for i = 1:min(5, length(onreactionsS6))
    fprintf('Gene %d: "%s" (ASCII: %s)\n', i, onreactionsS6{i}, mat2str(double(onreactionsS6{i})));
end

%% Checking reaction bounds
reactions_to_check = {'ATPS4m', 'GLCt1'};  % Add other reactions showing 1000
for i = 1:length(reactions_to_check)
    rxn_idx = find(strcmp(model0.rxns, reactions_to_check{i}));
    if ~isempty(rxn_idx)
        fprintf('%s bounds: [%.1f, %.1f]\n', reactions_to_check{i}, model0.lb(rxn_idx), model0.ub(rxn_idx));
    end
end

% Check how many reactions have upper bound of 1000
ub_1000 = sum(model0.ub == 1000);
fprintf('Number of reactions with upper bound = 1000: %d\n', ub_1000);

% Check default bounds in RECON1
fprintf('Max upper bound: %.1f\n', max(model0.ub));
fprintf('Most common upper bound: %.1f\n', mode(model0.ub));

%% 
mode_test = [];  % or just omit it
if isempty(mode_test)
    mode_test = 1;
end
fprintf('Mode is: %d\n', mode_test);  % Will print: Mode is: 1

% Try finding a gene ID as a reaction
test_gene = onreactionsS6{1};  % e.g., "1234_c"
rxn_idx = find(ismember(model0.rxns, test_gene));
if isempty(rxn_idx)
    fprintf('Gene ID %s NOT found in reactions!\n', test_gene);
end

%% Check if genes are in fact being found as reactions
%% Diagnostic: Check if genes are being found as reactions
test_genes = onreactionsS6(1:10);  % First 10 genes
found_count = 0;
not_found_count = 0;

fprintf('Checking if gene IDs are found as reactions:\n');
for i = 1:length(test_genes)
    rxnpos = find(ismember(model0.rxns, test_genes{i}));
    if isempty(rxnpos)
        not_found_count = not_found_count + 1;
        fprintf('  Gene %s: NOT FOUND in reactions\n', test_genes{i});
    else
        found_count = found_count + 1;
        fprintf('  Gene %s: FOUND as reaction at position %d\n', test_genes{i}, rxnpos);
    end
end

fprintf('\nSummary:\n');
fprintf('  Found as reactions: %d/%d\n', found_count, length(test_genes));
fprintf('  Not found: %d/%d\n', not_found_count, length(test_genes));

% Look at your reaction IDs
model0.rxns(1:20)  % What do these look like?

% Look at your gene IDs
model0.genes(1:20)  % What do these look like?

% Are any of them the same format?
intersect(model0.rxns, onreactionsS6)  % Any overlap?

%% Check constraint function parameters
% Verify the function received your inputs correctly
fprintf('=== Input Validation ===\n');
fprintf('Number of upregulated genes: %d\n', length(onreactionsS6));
fprintf('Number of downregulated genes: %d\n', length(offreactionsS6));
fprintf('Length of rho weights: %d\n', length(rhoS6));
fprintf('Length of kappa weights: %d\n', length(kappaS6));

% Check for mismatches
if length(onreactionsS6) ~= length(rhoS6)
    warning('Mismatch: %d genes but %d rho values', length(onreactionsS6), length(rhoS6));
end
if length(offreactionsS6) ~= length(kappaS6)
    warning('Mismatch: %d genes but %d kappa values', length(offreactionsS6), length(kappaS6));
end

%% Verify reactions are being constrained
% Before running constrained optimization, check which reactions your genes map to
mode = 0; % Since you're using gene IDs

% Test the gene-to-reaction mapping
fprintf('=== Checking Gene-to-Reaction Mapping ===\n');

% Check a few specific genes
test_genes = onreactionsS6(1:5);  % First 5 upregulated genes
for i = 1:length(test_genes)
    gene_idx = find(strcmp(model0.genes, test_genes{i}));
    if ~isempty(gene_idx)
        % Find reactions associated with this gene
        rxn_indices = find(model0.rxnGeneMat(:, gene_idx));
        rxn_names = model0.rxns(rxn_indices);
        fprintf('Gene %s affects reactions: %s\n', test_genes{i}, strjoin(rxn_names, ', '));
    else
        fprintf('Gene %s NOT FOUND in model\n', test_genes{i});
    end
end

%% Compare constrained vs Unconstrained Results
% Run unconstrained optimization first
fprintf('=== Comparing Constrained vs Unconstrained ===\n');

% Unconstrained FBA
FBA_unconstrained = optimizeCbModel(model0);
fprintf('Unconstrained ATP flux: %.3f\n', FBA_unconstrained.f);

% Constrained optimization
[fluxr16a, growthr16a, objectiver16a] = constrain_flux_regulation(model0,... 
    onreactionsS6, offreactionsS6, kappaS6, rhoS6, [], mode, minfluxflag);

fprintf('Constrained ATP flux: %.3f\n', growthr16a);
fprintf('Difference: %.3f\n', growthr16a - FBA_unconstrained.f);

% Check specific reactions that should be affected
sample_genes = onreactionsS6(1:min(10, length(onreactionsS6)));
fprintf('\n=== Checking Flux Changes in Targeted Reactions ===\n');
for i = 1:length(sample_genes)
    gene_idx = find(strcmp(model0.genes, sample_genes{i}));
    if ~isempty(gene_idx)
        rxn_indices = find(model0.rxnGeneMat(:, gene_idx));
        for j = 1:length(rxn_indices)
            rxn_idx = rxn_indices(j);
            unconstrained_flux = FBA_unconstrained.x(rxn_idx);
            constrained_flux = fluxr16a(rxn_idx);
            
            if abs(unconstrained_flux - constrained_flux) > 1e-6
                fprintf('Reaction %s: %.3f -> %.3f (gene: %s)\n', ...
                    model0.rxns{rxn_idx}, unconstrained_flux, constrained_flux, sample_genes{i});
            end
        end
    end
end


%% Troubleshooting why DeleteModelGenes in constrain_flux_regulation isn't working
% Check if any of your gene IDs match reaction IDs
fprintf('=== Checking Gene ID vs Reaction ID Overlap ===\n');

% Check upregulated genes
gene_rxn_matches_on = intersect(onreactionsS6, model0.rxns);
fprintf('Upregulated genes that match reaction names: %d out of %d\n', ...
    length(gene_rxn_matches_on), length(onreactionsS6));

if ~isempty(gene_rxn_matches_on)
    fprintf('Matching names: %s\n', strjoin(gene_rxn_matches_on(1:min(5,end)), ', '));
end

% Check downregulated genes  
gene_rxn_matches_off = intersect(offreactionsS6, model0.rxns);
fprintf('Downregulated genes that match reaction names: %d out of %d\n', ...
    length(gene_rxn_matches_off), length(offreactionsS6));

if ~isempty(gene_rxn_matches_off)
    fprintf('Matching names: %s\n', strjoin(gene_rxn_matches_off(1:min(5,end)), ', '));
end

% Check what your gene IDs actually look like vs reaction IDs
fprintf('\nExample gene IDs: %s\n', strjoin(onreactionsS6(1:min(3,end)), ', '));
fprintf('Example reaction IDs: %s\n', strjoin(model0.rxns(1:min(3,end)), ', '));

% Check if your genes control reactions with alternatives
fprintf('=== Checking for Pathway Redundancy ===\n');

sample_genes = onreactionsS6(1:min(10, length(onreactionsS6)));
for i = 1:length(sample_genes)
    gene_idx = find(strcmp(model0.genes, sample_genes{i}));
    if ~isempty(gene_idx)
        rxn_indices = find(model0.rxnGeneMat(:, gene_idx));
        
        for j = 1:min(3, length(rxn_indices))
            rxn_idx = rxn_indices(j);
            gene_rule = model0.grRules{rxn_idx};
            
            fprintf('Gene %s -> Reaction %s\n', sample_genes{i}, model0.rxns{rxn_idx});
            fprintf('  Gene rule: %s\n', gene_rule);
            
            % Check if reaction has alternative pathways
            if contains(gene_rule, ' or ') || contains(gene_rule, '|')
                fprintf('  -> HAS ALTERNATIVES (gene change wont matter much)\n');
            end
        end
    end
end

testgeneid = '30_AT1'

%% Are my up and down regulated genes essential?

fprintf('=== Gene-Reaction Association Analysis ===\n');

% Check if your genes are actually associated with reactions
total_associated_rxns = 0;
genes_with_rxns = 0;

for i = 1:min(10, length(onreactionsS6))  % Check first 10
    gene_idx = find(strcmp(model0.genes, onreactionsS6{i}));
    rxn_indices = find(model0.rxnGeneMat(:, gene_idx));
    
    fprintf('Gene %s: associated with %d reactions\n', onreactionsS6{i}, length(rxn_indices));
    
    if length(rxn_indices) > 0
        genes_with_rxns = genes_with_rxns + 1;
        total_associated_rxns = total_associated_rxns + length(rxn_indices);
        
        % Show first few reactions
        fprintf('  Reactions: %s\n', strjoin(model0.rxns(rxn_indices(1:min(3,end))), ', '));
        
        % Show gene rule for first reaction
        if ~isempty(rxn_indices)
            fprintf('  Gene rule example: %s\n', model0.grRules{rxn_indices(1)});
        end
    end
    fprintf('\n');
end

fprintf('Summary: %d/%d genes have reaction associations\n', genes_with_rxns, min(10, length(onreactionsS6)));
fprintf('Total reactions potentially affected: %d\n', total_associated_rxns);
%% Is deleteModelGenes working for converting genes to rxn?

fprintf('=== Testing deleteModelGenes Behavior ===\n');

% Test with one gene that we know is in the model
test_gene = onreactionsS6{1};
fprintf('Testing gene: %s\n', test_gene);

% Check what happens step by step
gene_idx = find(strcmp(model0.genes, test_gene));
rxn_indices = find(model0.rxnGeneMat(:, gene_idx));

fprintf('Gene index: %d\n', gene_idx);
fprintf('Associated reactions: %d\n', length(rxn_indices));

if ~isempty(rxn_indices)
    fprintf('Reaction names: %s\n', strjoin(model0.rxns(rxn_indices), ', '));
    
    % Check gene rules for these reactions
    for i = 1:min(3, length(rxn_indices))
        rxn_idx = rxn_indices(i);
        fprintf('Reaction %s gene rule: %s\n', model0.rxns{rxn_idx}, model0.grRules{rxn_idx});
    end
    
    % Now test deleteModelGenes
    [~, hasEffect, constrRxnNames, ~] = deleteModelGenes(model0, {test_gene});
    
    fprintf('\ndeleteModelGenes results:\n');
    fprintf('hasEffect: %d\n', hasEffect);
    fprintf('constrRxnNames: %d reactions\n', length(constrRxnNames));
    
    if ~isempty(constrRxnNames)
        fprintf('Constrained reactions: %s\n', strjoin(constrRxnNames, ', '));
    else
        fprintf('❌ No reactions constrained (this is the problem!)\n');
        fprintf('   This means the gene has ALTERNATIVE PATHWAYS\n');
    end
end
%% Testing of 15_AT1, a gene with only one reaction and that reaction is solely regulated by this gene

fprintf('=== Debugging Gene 15_AT1 and Reaction SRTNACT ===\n');

test_gene = '15_AT1';
expected_rxn = 'SRTNACT';

% 1. Verify the gene exists
gene_idx = find(strcmp(model0.genes, test_gene));
fprintf('Gene %s found at index: %d\n', test_gene, gene_idx);

% 2. Verify the reaction exists  
rxn_idx = find(strcmp(model0.rxns, expected_rxn));
fprintf('Reaction %s found at index: %d\n', expected_rxn, rxn_idx);

% 3. Check the gene-reaction matrix (FIX: convert sparse to full)
if ~isempty(gene_idx) && ~isempty(rxn_idx)
    is_associated = full(model0.rxnGeneMat(rxn_idx, gene_idx));  % ← FIXED
    fprintf('Gene-reaction association (should be 1): %d\n', is_associated);
    
    % 4. Check gene rule
    gene_rule = model0.grRules{rxn_idx};
    fprintf('Gene rule: "%s"\n', gene_rule);
    
    % 5. Check if reaction currently has flux
    sol = optimizeCbModel(model0);
    if ~isempty(sol.x)
        current_flux = sol.x(rxn_idx);
        fprintf('Current flux through %s: %.6f\n', expected_rxn, current_flux);
    else
        fprintf('No solution found - model might be infeasible\n');
    end
    
    % 6. Test deleteModelGenes
    fprintf('\n=== deleteModelGenes Test ===\n');
    
    [model_deleted, hasEffect, constrRxnNames, deletedGenes] = deleteModelGenes(model0, {test_gene});
    
    fprintf('hasEffect: %d\n', hasEffect);
    fprintf('deletedGenes: %s\n', strjoin(deletedGenes, ', '));
    fprintf('constrRxnNames (%d total): %s\n', length(constrRxnNames), strjoin(constrRxnNames, ', '));
    
    if ~isempty(constrRxnNames)
        fprintf('✓ Reaction was constrained as expected\n');
    else
        fprintf('❌ No reactions constrained - investigating why...\n');
        
        % Check what happened to our specific reaction
        if ismember(expected_rxn, model_deleted.rxns)
            deleted_rxn_idx = find(strcmp(model_deleted.rxns, expected_rxn));
            deleted_gene_rule = model_deleted.grRules{deleted_rxn_idx};
            fprintf('  Reaction still exists with gene rule: "%s"\n', deleted_gene_rule);
            
            % Check bounds
            fprintf('  Reaction bounds in deleted model: [%.3f, %.3f]\n', ...
                model_deleted.lb(deleted_rxn_idx), model_deleted.ub(deleted_rxn_idx));
        else
            fprintf('  Reaction was removed from model\n');
        end
    end
else
    if isempty(gene_idx)
        fprintf('❌ Gene %s not found in model\n', test_gene);
    end
    if isempty(rxn_idx)
        fprintf('❌ Reaction %s not found in model\n', expected_rxn);
    end
end


% Check for hidden characters or formatting problems
fprintf('\n=== Gene Rule Character Analysis ===\n');
if ~isempty(rxn_idx)
    gene_rule = model0.grRules{rxn_idx};
    fprintf('Gene rule length: %d\n', length(gene_rule));
    fprintf('Gene rule as ASCII: %s\n', mat2str(double(gene_rule)));
    
    % Clean comparison
    clean_rule = strtrim(gene_rule);
    clean_gene = strtrim(test_gene);
    fprintf('Clean rule: "%s"\n', clean_rule);
    fprintf('Clean gene: "%s"\n', clean_gene);
    fprintf('Exact match: %d\n', strcmp(clean_rule, clean_gene));
end

% Check if there's a mismatch in the model structure
fprintf('\n=== Model Integrity Check ===\n');
fprintf('Total genes in model: %d\n', length(model0.genes));
fprintf('Total reactions in model: %d\n', length(model0.rxns));
fprintf('Gene-reaction matrix size: %d x %d\n', size(model0.rxnGeneMat, 1), size(model0.rxnGeneMat, 2));

% Verify matrix dimensions match
if size(model0.rxnGeneMat, 1) ~= length(model0.rxns)
    fprintf('❌ Matrix rows dont match reaction count!\n');
end
if size(model0.rxnGeneMat, 2) ~= length(model0.genes)
    fprintf('❌ Matrix columns dont match gene count!\n');
end

% Check COBRA version - different versions handle gene deletion differently
fprintf('\n=== COBRA Version Check ===\n');
try
    cobra_version = getCobraVersion();
    fprintf('COBRA version: %s\n', cobra_version);
catch
    fprintf('Could not determine COBRA version\n');
end


% Try different input formats
fprintf('\n=== Testing Different deleteModelGenes Inputs ===\n');

% Test with cell array (current method)
[~, ~, constr1, ~] = deleteModelGenes(model0, {test_gene});
fprintf('Input as cell array: %d constrained reactions\n', length(constr1));

% Test with string array
try
    [~, ~, constr2, ~] = deleteModelGenes(model0, string(test_gene));
    fprintf('Input as string: %d constrained reactions\n', length(constr2));
catch
    fprintf('String input failed\n');
end

% Test with character array
try
    [~, ~, constr3, ~] = deleteModelGenes(model0, test_gene);
    fprintf('Input as char: %d constrained reactions\n', length(constr3));
catch
    fprintf('Char input failed\n');
end


%% What is deleteModelGenes actually doing?

fprintf('=== Deep deleteModelGenes Investigation ===\n');

test_gene = '15_AT1';
expected_rxn = 'SRTNACT';

% Get the indices we confirmed work
gene_idx = find(strcmp(model0.genes, test_gene));
rxn_idx = find(strcmp(model0.rxns, expected_rxn));

fprintf('Before deletion:\n');
fprintf('  Gene rule: "%s"\n', model0.grRules{rxn_idx});
fprintf('  Reaction bounds: [%.3f, %.3f]\n', model0.lb(rxn_idx), model0.ub(rxn_idx));

% Test deletion and capture ALL outputs
[model_deleted, hasEffect, constrRxnNames, deletedGenes] = deleteModelGenes(model0, {test_gene});

fprintf('\ndeleteModelGenes outputs:\n');
fprintf('  hasEffect: %d\n', hasEffect);
fprintf('  deletedGenes: %s\n', strjoin(deletedGenes, ', '));
fprintf('  constrRxnNames: %d reactions\n', length(constrRxnNames));

% Check what happened to our reaction in the deleted model
if ismember(expected_rxn, model_deleted.rxns)
    deleted_rxn_idx = find(strcmp(model_deleted.rxns, expected_rxn));
    fprintf('\nAfter deletion:\n');
    fprintf('  Reaction still exists: YES\n');
    fprintf('  New gene rule: "%s"\n', model_deleted.grRules{deleted_rxn_idx});
    fprintf('  New bounds: [%.3f, %.3f]\n', model_deleted.lb(deleted_rxn_idx), model_deleted.ub(deleted_rxn_idx));
    
    % Check if bounds changed
    bounds_changed = (model0.lb(rxn_idx) ~= model_deleted.lb(deleted_rxn_idx)) || ...
                    (model0.ub(rxn_idx) ~= model_deleted.ub(deleted_rxn_idx));
    fprintf('  Bounds changed: %d\n', bounds_changed);
    
    % Test if reaction can still carry flux
    model_test = model_deleted;
    model_test = changeObjective(model_test, expected_rxn);
    sol_test = optimizeCbModel(model_test);
    
    if ~isempty(sol_test.x)
        fprintf('  Max possible flux: %.6f\n', sol_test.f);
        if abs(sol_test.f) < 1e-6
            fprintf('  -> Reaction is effectively blocked\n');
        else
            fprintf('  -> Reaction can still carry flux (problem!)\n');
        end
    end
else
    fprintf('\nReaction was completely removed from model\n');
end

%% Is DeleteModelGenes reporting weird?

fprintf('=== Testing Constraint Detection Logic ===\n');

test_gene = '15_AT1';
expected_rxn = 'SRTNACT';
rxn_idx = find(strcmp(model0.rxns, expected_rxn));

% Test if reaction is actually blocked in the deleted model
[model_deleted, hasEffect, constrRxnNames, deletedGenes] = deleteModelGenes(model0, {test_gene});

fprintf('Original model - SRTNACT flux range:\n');
% Test flux variability in original model
model_orig_test = changeObjective(model0, expected_rxn);
sol_max_orig = optimizeCbModel(model_orig_test, 'max');
sol_min_orig = optimizeCbModel(model_orig_test, 'min');

fprintf('  Max flux: %.6f\n', sol_max_orig.f);
fprintf('  Min flux: %.6f\n', sol_min_orig.f);

fprintf('\nDeleted model - SRTNACT flux range:\n');
deleted_rxn_idx = find(strcmp(model_deleted.rxns, expected_rxn));
model_del_test = changeObjective(model_deleted, expected_rxn);
sol_max_del = optimizeCbModel(model_del_test, 'max');
sol_min_del = optimizeCbModel(model_del_test, 'min');

fprintf('  Max flux: %.6f\n', sol_max_del.f);
fprintf('  Min flux: %.6f\n', sol_min_del.f);

% The reaction IS constrained if both max and min are 0
is_actually_constrained = (abs(sol_max_del.f) < 1e-6) && (abs(sol_min_del.f) < 1e-6);
fprintf('\nReaction is actually constrained: %d\n', is_actually_constrained);
fprintf('But deleteModelGenes reported hasEffect: %d\n', hasEffect);

if is_actually_constrained && hasEffect == 0
    fprintf('❌ CONFIRMED: deleteModelGenes has a reporting bug!\n');
end

%% Funcitonal test

fprintf('\n=== Alternative: Flux-Based Gene Effect Detection ===\n');

% Find reactions that are actually affected by gene deletion
affected_reactions = [];
affected_weights = [];

for i = 1:min(10, length(onreactionsS6))  % Test first 10 genes
    gene_name = onreactionsS6{i};
    
    % Get reactions associated with this gene
    gene_idx = find(strcmp(model0.genes, gene_name));
    if ~isempty(gene_idx)
        rxn_indices = find(model0.rxnGeneMat(:, gene_idx));
        
        % Test each reaction
        for j = 1:length(rxn_indices)
            rxn_idx = rxn_indices(j);
            rxn_name = model0.rxns{rxn_idx};
            
            % Test if deleting gene affects this reaction's flux capacity
            [model_del, ~, ~, ~] = deleteModelGenes(model0, {gene_name});
            
            % Check max flux before and after
            model_test_orig = changeObjective(model0, rxn_name);
            model_test_del = changeObjective(model_del, rxn_name);
            
            sol_orig = optimizeCbModel(model_test_orig, 'max');
            sol_del = optimizeCbModel(model_test_del, 'max');
            
            flux_change = abs(sol_orig.f - sol_del.f);
            
            if flux_change > 1e-6  % Significant change
                affected_reactions = [affected_reactions; {rxn_name}];
                affected_weights = [affected_weights; rhoS6(i)];
                fprintf('Gene %s affects %s (flux change: %.6f)\n', ...
                    gene_name, rxn_name, flux_change);
            end
        end
    end
end

fprintf('\nFound %d reactions actually affected by gene expression\n', length(affected_reactions));

% Now use these with mode = 1
if ~isempty(affected_reactions)
    mode = 1;
    [flux_fixed, growth_fixed, obj_fixed] = constrain_flux_regulation(model0,... 
        affected_reactions, {}, {}, affected_weights, [], mode, minfluxflag);
    
    fprintf('ATP flux with functional gene mapping: %.3f\n', growth_fixed);
end
%% Fixed deleteModelGenes, now I need to figure out my indexing issues:

fprintf('=== Array Size Diagnostic ===\n');
fprintf('Length of onreactionsS6 (genes): %d\n', length(onreactionsS6));
fprintf('Length of rhoS6 (weights): %d\n', length(rhoS6));
fprintf('Length of offreactionsS6 (genes): %d\n', length(offreactionsS6));
fprintf('Length of kappaS6 (weights): %d\n', length(kappaS6));

% Test what deleteModelGenes returns
[~, ~, test_on_rxns, ~] = deleteModelGenes(model0, onreactionsS6);
[~, ~, test_off_rxns, ~] = deleteModelGenes(model0, offreactionsS6);

fprintf('\nAfter deleteModelGenes conversion:\n');
fprintf('On reactions: %d\n', length(test_on_rxns));
fprintf('Off reactions: %d\n', length(test_off_rxns));

if length(test_off_rxns) > length(kappaS6)
    fprintf('❌ MISMATCH: %d reactions but only %d kappa weights\n', ...
        length(test_off_rxns), length(kappaS6));
end

%% TEST
[fluxstate_naive,grate_naive,solverobj_naive]=constrain_flux_regulation(model_MGSA, genelistup, genelistdown, 1, 1, 1E-3, 0);

[fluxstate_s6,ATP_S6,solverobj_S6]=constrain_flux_regulation(model0, onreactionsS6, offreactionsS6, 1, 1, 1E-3, 0);

newIndices = sort([1:height(kappaS6), offindS6(2:end)]);
kappaS6 = kappaS6(newIndices, 1);