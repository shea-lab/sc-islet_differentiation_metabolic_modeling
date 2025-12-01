function [reactions_out, weights_out] = mapGenesToReactions(model, genes_in, weights_in, aggregation_method)
% mapGenesToReactions - Convert gene list to reaction list with proper
% weight handling. First run process_upregulated/downregulated_genes to
% obtain a proper list of genes and their associated log2FC, then feed in
% the genes and rho/kappa obtained from that. Written with the aid of
% UM-GPT.

% You will not need this if you're feeding in genes to constrain_flux_reg
% with mode set to 0, but you will miss out on individual weights for
% genes.
%
% INPUTS:
%   model - COBRA model structure
%   genes_in - Cell array of gene IDs
%   weights_in - Array of weights (e.g., log2 fold changes) corresponding
%               to genes_in. This is rho or kappa. SUPPLY KAPPA AS A
%               POSITIVE VALUE USING ABS() - CONSTRAIN_FLUX_REG WILL NOT USE NEGATIVE VALUES
%   aggregation_method - (optional) How to combine weights for reactions with multiple genes
%                        'min' (default for ON), 'max', 'mean', 'median'
%
% OUTPUTS:
%   reactions_out - Cell array of reaction IDs (no duplicates)
%   weights_out - Array of weights corresponding to reactions_out

    if nargin < 4 || isempty(aggregation_method)
        aggregation_method = 'min';  % Conservative default
    end
    
    % Validate inputs
    if length(genes_in) ~= length(weights_in)
        error('genes_in and weights_in must have the same length');
    end
    
    % Initialize map to track reactions and their associated weights
    rxnWeightMap = containers.Map();
    
    % Process each gene
    for i = 1:length(genes_in)
        % Find reactions affected by this gene
        [~, ~, affectedRxns, ~] = deleteModelGenes(model, genes_in(i));
        
        % Add this gene's weight to all affected reactions
        for j = 1:length(affectedRxns)
            rxnName = affectedRxns{j};
            weight = weights_in(i);
            
            % Accumulate weights for this reaction
            if isKey(rxnWeightMap, rxnName)
                rxnWeightMap(rxnName) = [rxnWeightMap(rxnName), weight];
            else
                rxnWeightMap(rxnName) = weight;
            end
        end
    end
    
    % Convert map to output arrays
    reactions_out = keys(rxnWeightMap)';
    weights_out = zeros(length(reactions_out), 1);
    
    % Aggregate weights for reactions affected by multiple genes. The
    % default is to use the minimum, which is conservative.
    for i = 1:length(reactions_out)
        weights = rxnWeightMap(reactions_out{i});
        
        switch lower(aggregation_method)
            case 'min'
                weights_out(i) = min(weights);
            case 'max'
                weights_out(i) = max(weights);
            case 'mean'
                weights_out(i) = mean(weights);
            case 'median'
                weights_out(i) = median(weights);
            otherwise
                error('Unknown aggregation method: %s', aggregation_method);
        end
    end
    
    % Display statistics
    fprintf('Gene to Reaction Mapping Summary:\n');
    fprintf('  Input genes: %d\n', length(genes_in));
    fprintf('  Output reactions: %d\n', length(reactions_out));
    fprintf('  Aggregation method: %s\n', aggregation_method);
    
    % Check for reactions with multiple genes
    nMultiple = sum(cellfun(@length, values(rxnWeightMap)) > 1);
    fprintf('  Reactions affected by multiple genes: %d\n', nMultiple);
    
    if nMultiple > 0
        fprintf('  Examples of multi-gene reactions:\n');
        count = 0;
        rxnNames = keys(rxnWeightMap);
        for i = 1:length(rxnNames)
            weights = rxnWeightMap(rxnNames{i});
            if length(weights) > 1 && count < 5  % Show first 5 examples
                fprintf('    %s: %d genes, weights [', rxnNames{i}, length(weights));
                fprintf('%.4f ', weights);
                fprintf('] -> %.4f\n', weights_out(strcmp(reactions_out, rxnNames{i})));
                count = count + 1;
            end
        end
    end
    fprintf('\n');
end