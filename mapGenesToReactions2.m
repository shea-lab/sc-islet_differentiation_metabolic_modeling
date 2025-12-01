%% Helper function for gene-to-reaction mapping
function [reactions, weights] = mapGenesToReactions2(model, geneIDs, uniformWeight)
    % Maps genes to reactions with uniform weighting
    % Inputs:
    %   model - COBRA model structure
    %   geneIDs - array of gene IDs (numeric)
    %   uniformWeight - scalar weight to apply to all reactions
    % Outputs:
    %   reactions - cell array of reaction IDs (may contain duplicates if gene maps to multiple reactions)
    %   weights - vector of weights (all equal to uniformWeight)
    
    rxnList = {};
    
    if isempty(geneIDs)
        reactions = {};
        weights = [];
        return;
    end
    
    for i = 1:length(geneIDs)
        % Convert gene ID to string for comparison
        if isnumeric(geneIDs)
            geneID = num2str(geneIDs(i));
        else
            geneID = geneIDs{i};
        end
        
        % Find matching genes (handling compartment suffixes like _c, _m)
        geneMatches = strcmp(regexprep(model.genes, '_\S*$', ''), geneID);
        geneIndices = find(geneMatches);
        
        if isempty(geneIndices)
            warning('Gene %s not found in model', geneID);
            continue;
        end
        
        % Get all reactions affected by this gene (across all compartments)
        for gIdx = 1:length(geneIndices)
            affectedRxns = model.rxns(model.rxnGeneMat(:, geneIndices(gIdx)) > 0);
            if ~isempty(affectedRxns)
                rxnList = [rxnList; affectedRxns];
            end
        end
    end
    
    % Return reactions (with duplicates) and their weights
    reactions = rxnList;
    weights = uniformWeight * ones(length(reactions), 1);
end