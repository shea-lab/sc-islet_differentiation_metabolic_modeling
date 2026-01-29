function [rhoS6, kappaS6, onreactionsS6, offreactionsS6] = flux_gene_reg(RECONddsgenes,recongeneids,model0,FC_threshold)
%flux_gene_reg
%   Generates an array of rho and kappa to provide reaction weights that
%   are a result of gene regulation in a metabolic flux model. Inputs are a
%   list of differentially expressed genes with their Log2FC, a list of 
%   RECON1 gene ids with the compartment notation removed, and the RECON1
%   model after gene deletion. Will output Rho, Kappa, and a list of
%   upregulated and downregulated genes. The S6 after each output is a
%   consequence of adapting previously written code for this function.

negFC_threshold = -FC_threshold;

%RECONddsgenes = sortrows(RECONddsgenes); %this is literally useless
onreactionsTS6 = RECONddsgenes(table2array(RECONddsgenes(:,3))>FC_threshold,1); %extract gene_ids that have log2FC greater than 0
rhoTS6 = RECONddsgenes(table2array(RECONddsgenes(:,3))>FC_threshold,3); %extract the corresponding log2FC
RindonS6 = ismember(recongeneids,table2array(onreactionsTS6)); %determine which genes in recon exist in our upregulated DEGs
onreactionsS6 = model0.genes(RindonS6); %Now pull those identified genes out from Recon, so the notation is correct
sorttab = [onreactionsS6, regexprep(onreactionsS6, '_\S*$', '')]; %create a list of identified genes, removing the comparmental notation
sorttab2 = sorttab(:,2); %extract the modified gene_ids - these have the compartmental notation removed
sorttab2 = str2double(sorttab2); %make sure they're numeric values and not strings
[~, sortind] = sortrows(sorttab2); %sort the genes for some reason
onreactionsS6 = onreactionsS6(sortind,:); %apply the same sorting to our gene list
lenonS6 = 1:length(onreactionsS6); %create a vector of indices from 1 to the length of gene list
[~, iaon6, ~] = unique(regexprep(onreactionsS6, '_\S*$', '')); %find unique gene IDs and returns their first occurence - checking for dupes
onindS6 = setdiff(lenonS6, iaon6'); %identifies indices of duplicate genes
rhoS6 = [rhoTS6(1:onindS6(1)-1,1);rhoTS6(onindS6(1)-1,1);rhoTS6(onindS6(1):height(rhoTS6),1)];
for i=2:length(onindS6)
    rhoS6 = [rhoS6(1:onindS6(i)-1,1);rhoS6(onindS6(i),1);rhoS6(onindS6(i):height(rhoS6),1)];
end
rhoS6 = table2array(rhoS6);

offreactionsTS6 = RECONddsgenes(table2array(RECONddsgenes(:,3))<negFC_threshold,1);
kappaTS6 = RECONddsgenes(table2array(RECONddsgenes(:,3))<negFC_threshold,3);
RindoffS6 = ismember(recongeneids,table2array(offreactionsTS6));
offreactionsS6 = model0.genes(RindoffS6);
sorttab = [offreactionsS6, regexprep(offreactionsS6, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
offreactionsS6 = offreactionsS6(sortind,:);
lenoffS6 = 1:length(offreactionsS6);
[~, iaoff6, ~] = unique(regexprep(offreactionsS6, '_\S*$', ''));
offindS6 = setdiff(lenoffS6, iaoff6');
kappaS6 = [kappaTS6(1:offindS6(1)-1,1);kappaTS6(offindS6(1)-1,1);kappaTS6(offindS6(1):height(kappaTS6),1)];
for i=2:length(offindS6)
    kappaS6 = [kappaS6(1:offindS6(i)-1,1);kappaS6(offindS6(i),1);kappaS6(offindS6(i):height(kappaS6),1)];
end
kappaS6 = table2array(kappaS6);