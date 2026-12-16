# SC-Islet_Differentiation_Metabolic_Modeling_MLT
Scripts and files to perform metabolic FBA on SC-islets using bulk RNA sequencing data. Feel free to reach out to tanml@umich.edu for any questions or concerns

## Dependencies
All of the scripts and function require MATLAB, cobratoolbox, and gurobi.

## File/Folder description

``RECON1analysis_20251013_baseline_preconvert_uniformWeights_MLT_v4.m`` is the current script for modeling the different stages of SC-islet differentiation. Please refer to the script for a more detailed overview  of how to use it and how it works

``RECON1analysis_20251013_WY_treated_uniform_weights_MLT_v4.m`` is a secondary script that specifically models SC-islet metabolism in response to WY treatment, using bulk sequencing data from Lietzke, A. C., Walker, E. M., Bealer, E., Crumley, K., King, J., Stendahl, A. M., ... & Soleimanpour, S. A. (2025). Limitations in PPARα-dependent mitochondrial programming restrain the differentiation of human stem cell-derived β cells. Nature Communications, 16(1), 11037.

``/DEGs`` contain the lists of differentially expressed genes for each stage relative to human islets, as well as WY treatment and vehicle treatment of stage 6 SC-islets relative to mature human islets

``/Analyses scripts`` contain helpful scripts that were used to obtain subsystem and reaction level comparisons of specific simulations

``/Functions`` contains necessary functions that are called in the main scripts listed at the beginning of this readme

``/Utilities and troubleshooting`` contain helpful scripts to better understand the modeling and troubleshoot certain features
