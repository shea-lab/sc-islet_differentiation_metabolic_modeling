function [gene_list, kappa_values] = process_downregulated_genes(ddsgenes_table, recongeneids, model0, FC_threshold)
%process_downregulated_genes - This will replace the code that was
%originally written to match genes to their log2FC as kappa. The previous
%code caused shifting in indices, resulting in mismatch.

%INPUTS:
%   ddsgenes_table - list of differentially expressed genes with log2FC
%   recongeneids - table of gene IDs extracted from RECON as doubles
%   model0 - Your metabolic model, with objective function applied
%   FC_threshold - Log2FC threshold determine which genes are actually
%                  downregulated. Note this should be supplied as a
%                  positive value - will become negative in function.

%OUTPUTS:
%   gene_list - list of downregulated genes
%   kappa_values - associated log2FC to be used as weights

    % Filter downregulated genes (log2FC < 0)
    downregulated_idx = table2array(ddsgenes_table(:,3)) < -1*FC_threshold;
    downregulated_genes = table2array(ddsgenes_table(downregulated_idx, 1));
    downregulated_log2fc = table2array(ddsgenes_table(downregulated_idx, 3));
    
    % Find which model genes correspond to downregulated genes
    model_match_idx = ismember(recongeneids, downregulated_genes);
    matched_model_genes = model0.genes(model_match_idx);
    
    % Create mapping: for each model gene, find its base gene and get log2FC
    base_gene_ids = regexprep(matched_model_genes, '_\S*$', '');  % Remove compartment suffix
    
    % **FIXED MAPPING STEP**
    % Using ismember properly with logical indexing
    kappa_matched = zeros(length(matched_model_genes), 1);
    
    for i = 1:length(matched_model_genes)
        % Find which upregulated gene matches this model gene's base ID
        base_id = base_gene_ids{i};
        
        % Convert to same data type for comparison
        if isnumeric(downregulated_genes)
            base_id_num = str2double(base_id);
            match_idx = find(downregulated_genes == base_id_num, 1);
        else
            match_idx = find(strcmp(downregulated_genes, base_id), 1);
        end
        
        if ~isempty(match_idx)
            kappa_matched(i) = downregulated_log2fc(match_idx);
        end
    end
    
    % Sort by numeric gene ID for consistency
    numeric_ids = str2double(base_gene_ids);
    [~, sort_order] = sort(numeric_ids);
    
    gene_list = matched_model_genes(sort_order);
    kappa_values = kappa_matched(sort_order);
    
    % Verify sizes match
    assert(length(gene_list) == length(kappa_values), ...
           'Size mismatch between up regulated genes and log2FC values');

end