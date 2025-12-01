function [gene_list, rho_values] = process_upregulated_genes(ddsgenes_table, recongeneids, model0, FC_threshold)
%process_upregulated_genes - This will replace the code that was
%originally written to match genes to their log2FC as rho. The previous
%code caused shifting in indices, resulting in mismatch.

%INPUTS:
%   ddsgenes_table - list of differentially expressed genes with log2FC
%   recongeneids - table of gene IDs extracted from RECON as doubles
%   model0 - Your metabolic model, with objective function applied
%   FC_threshold - Log2FC threshold determine which genes are actually
%                  downregulated.

%OUTPUTS:
%   gene_list - list of upregulated genes
%   rho_values - associated log2FC to be used as weights

    % Filter upregulated genes (log2FC > 0)
    upregulated_idx = table2array(ddsgenes_table(:,3)) > FC_threshold;
    upregulated_genes = table2array(ddsgenes_table(upregulated_idx, 1));
    upregulated_log2fc = table2array(ddsgenes_table(upregulated_idx, 3));
    
    % Find which model genes correspond to upregulated genes
    model_match_idx = ismember(recongeneids, upregulated_genes);
    matched_model_genes = model0.genes(model_match_idx);
    
    % Create mapping: for each model gene, find its base gene and get log2FC
    base_gene_ids = regexprep(matched_model_genes, '_\S*$', '');  % Remove compartment suffix
    
    % **FIXED MAPPING STEP**
    % Using ismember properly with logical indexing
    rho_matched = zeros(length(matched_model_genes), 1);
    
    for i = 1:length(matched_model_genes)
        % Find which upregulated gene matches this model gene's base ID
        base_id = base_gene_ids{i};
        
        % Convert to same data type for comparison
        if isnumeric(upregulated_genes)
            base_id_num = str2double(base_id);
            match_idx = find(upregulated_genes == base_id_num, 1);
        else
            match_idx = find(strcmp(upregulated_genes, base_id), 1);
        end
        
        if ~isempty(match_idx)
            rho_matched(i) = upregulated_log2fc(match_idx);
        end
    end
    
    % Sort by numeric gene ID for consistency
    numeric_ids = str2double(base_gene_ids);
    [~, sort_order] = sort(numeric_ids);
    
    gene_list = matched_model_genes(sort_order);
    rho_values = rho_matched(sort_order);
    
    % Verify sizes match
    assert(length(gene_list) == length(rho_values), ...
           'Size mismatch between up regulated genes and log2FC values');

end