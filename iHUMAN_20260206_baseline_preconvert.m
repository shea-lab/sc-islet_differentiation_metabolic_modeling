%% Baseline metabolic modeling of Stage 0 - 6 with uniform weights

% NOTE: THIS IS THE CURRENT VERSION THAT IS USED TO PERFORM FBA ON STAGE 0
% - 6 AND HI

% CHANGELOG:
% Last updated on 20260120 by Matt Tan (MLT)

% Modified script to account for file structure for better organization

% Corrected the PCA plot - now correctly transposes and plots scores
% instead of loadings

% Corrected stage 3 differential gene expression data - it was literally
% the same file as stage 2 before

% Corrected stage 6 DEG data - it was previously set to cutoff at p = 0.05
% instead of 0.01 like every other DEG file

%Purpose of this script is to perform gene regulated FBA on all stages of
%stem cell derived islets to derive baselines metabolic pathways.
%This is a modified version of Jess's script with corrections to
%gene/reaction handling and DEG table generation. Modified from the
%RECON1analysis_2024_03_07.m file.

%The key difference in this script from my other baseline script is that
%this will preconvert the genes to reactions and keep the associated
%log2FC, which can then be used as rho and kappa on a per gene/rxn basis.
%However, this version of the script uses uniform weights for all rho and
%kappa, with a log2FC threshold normally set to 1/-1 to define
%upregulated/downregulated genes

%This script also contains a section to do knock-in and knock-out screening of
%downregulated genes is S6. Can easily adapt to other stages if necessary.

%You will need to generate .CSV files of differentially expressed genes
%using DESeq2, with entrez gene IDs in the first column. Will additionally
%need a list of zero expressed genes between all of your samples. There are
%R scripts that can do this.

%Use atp.c exchange reaction as the objective (same as Sriram's lab
%approach), use the exchange rxn bounds here that Nickels uses.

%% Initialization. Make sure everything you need is in one folder

if (exist('optimizeCbModel') == 2)
    disp('COBRA Toolbox is already initialized');
else
initCobraToolbox %load COBRA. if you have problems, run this manually
end

selpath = uigetdir('','Select the directory with all of your files'); %select directory containing your files
cd(selpath); %make that directory the current directory
addpath(genpath(selpath)) %add the directory and subfolders to path

%% Load model and generate gene-rxn rules to convert genes to rxns
%load('iHuman/Human-GEM/model/Human-GEM.mat'); %load rconstruction
load('iHuman/Human-GEM_updated.mat');
model = ihuman;
%model = ravenCobraWrapper(model); %make iHuman compatible with Cobra

% change gene format to entrez, which is what we have
[model.grRules, model.genes, model.rxnGeneMat] = translateGrRules(ihuman.grRules, 'Entrez');

model = generateRules(model); %Need to convert the gene-rxn rules

%% CHANGE OBJECTIVE
%Set ATP production as objective function using COBRA
%modelATP = addExchangeRxn(model,{'MAM01371c'},0,100); 
%   modelATP.c(find(modelATP.c)) = 0; % sets any other objective to 0
%   modelATP.c(end) = 1;
%fprintf('Objective set to: %s\n', modelATP.rxns{modelATP.c ~= 0});

%Set ATP production as objective using RAVEN - preferred
[modelATP, addedRxns] = addExchangeRxns(model, 'out', 'MAM01371c');
   modelATP.c(find(modelATP.c)) = 0; % sets any other objective to 0
   modelATP.c(end) = 1;
   modelATP.ub(end) = 100;
   modelATP.subSystems{12972,1}{1,1} = 'Exchange/demand reactions';
   fprintf('Objective set to: %s\n', modelATP.rxns{modelATP.c ~= 0});

%Alternative for ATP hydrolysis
%modelATP = changeObjective(model, 'MAR03964');
%fprintf('Objective set to: %s\n', modelATP.rxns{modelATP.c ~= 0});

%% Remove zero expressed genes

%Load file with gene ids of zero expessed genes
zerogeneids = readtable('DEGs/zerogenes.csv'); %This is important, should be a list of zero expressed genes incorporating ALL YOUR DEG CONDITIONS
zeroidsmat = table2array(zerogeneids);
zeroidsmat(isnan(zeroidsmat)) = [];
recongeneids = str2double(modelATP.genes); %We now have a list of genes from the model in a double format!
zeroidind = ismember(recongeneids,zeroidsmat); 
zeroinds = find(zeroidind ==1); %Find indices for 0 genes
RECON0genes = modelATP.genes(zeroinds); %Generate list of 0 expressed genes

%Model 0 is our new model with zero expressed genes deleted
[model0, hasEffect0, constrRxnNames0, deletedGenes0] = deleteModelGenes(modelATP, RECON0genes); 
fprintf('Deleted %d genes\n', length(deletedGenes0));
fprintf('Affected %d reactions\n', sum(hasEffect0));

% Rebuild gene ID list from the modified model
recongeneids = str2double(model0.genes);

%% SET DEFAULT BOUNDS AND EXCHANGE REACTION CONSTRAINTS (I NEED TO WORK ON THIS)
%Change the lowerbounds to a negative number to represent uptake from the
%media. Positive numbers here would indicate secretion. To completely open
%up (unrestrict) nutrient uptake, set lowerbound to something high (like
%negative 1000).

model0 = default_bounds_nickles_iHuman(model0); % these are bounds used by Nickels

%% Load differentially expressed genes from DESeq2
% Load DEGs, and find which genes actually exist in the model. Note that we
% are using a p value cutoff of 0.01 (previous HI vs S6 used 0.05 for some
% reason).

% HI vs S6
ddsgenes = readtable('DEGs/ddsgenes_v2.csv'); % Updated DEGs, p-val 0.01 cutoff
ddsgenesid = ddsgenes(:,1);
ddsgenesmat = table2array(ddsgenesid);
diffgeneind = ismember(ddsgenesmat,recongeneids); %Make sure our genes actually exist in the model
diffind = find(diffgeneind==1); %Find indices of dds table for differentially expressed genes in the model
RECONddsgenes = ddsgenes(diffind,:); %New table of DESeq output for genes in model

% HI vs S6 good
ddsgenes6g = readtable('DEGs/ddsgenesS6good.csv');
ddsgenesid6g = ddsgenes6g(:,1);
ddsgenesmat6g = table2array(ddsgenesid6g);
diffgeneind6g = ismember(ddsgenesmat6g,recongeneids);
diffind6g = find(diffgeneind6g==1); %Find indices of dds table for differentially expressed genes in the model
RECONddsgenes6g = ddsgenes6g(diffind6g,:); %New table of DESeq output for genes in model

% HI vs S6 bad
ddsgenes6b = readtable('DEGs/ddsgenesS6bad.csv');
ddsgenesid6b = ddsgenes6b(:,1);
ddsgenesmat6b = table2array(ddsgenesid6b);
diffgeneind6b = ismember(ddsgenesmat6b,recongeneids);
diffind6b = find(diffgeneind6b==1); %Find indices of dds table for differentially expressed genes in the model
RECONddsgenes6b = ddsgenes6b(diffind6b,:); %New table of DESeq output for genes in model

% HI vs S0
ddsgenesS0 = readtable('DEGs/ddsgenesS0.csv');
ddsgenesidS0 = ddsgenesS0(:,1);
ddsgenesmatS0 = table2array(ddsgenesidS0);
diffgeneindS0 = ismember(ddsgenesmatS0,recongeneids);
diffindS0 = find(diffgeneindS0==1); 
RECONddsgenesS0 = ddsgenesS0(diffindS0,:); 

% HI vs S1
ddsgenesS1 = readtable('DEGs/ddsgenesS1.csv');
ddsgenesidS1 = ddsgenesS1(:,1);
ddsgenesmatS1 = table2array(ddsgenesidS1);
diffgeneindS1 = ismember(ddsgenesmatS1,recongeneids);
diffindS1 = find(diffgeneindS1==1); 
RECONddsgenesS1 = ddsgenesS1(diffindS1,:); 

% HI vs S2
ddsgenesS2 = readtable('DEGs/ddsgenesS2.csv');
ddsgenesidS2 = ddsgenesS2(:,1);
ddsgenesmatS2 = table2array(ddsgenesidS2);
diffgeneindS2 = ismember(ddsgenesmatS2,recongeneids);
diffindS2 = find(diffgeneindS2==1); 
RECONddsgenesS2 = ddsgenesS2(diffindS2,:); 

% HI vs S3
ddsgenesS3 = readtable('DEGs/ddsgenesS3_v2.csv');
ddsgenesidS3 = ddsgenesS3(:,1);
ddsgenesmatS3 = table2array(ddsgenesidS3);
diffgeneindS3 = ismember(ddsgenesmatS3,recongeneids);
diffindS3 = find(diffgeneindS3==1); 
RECONddsgenesS3 = ddsgenesS3(diffindS3,:); 

% HI vs S4
ddsgenesS4 = readtable('DEGs/ddsgenesS4.csv');
ddsgenesidS4 = ddsgenesS4(:,1);
ddsgenesmatS4 = table2array(ddsgenesidS4);
diffgeneindS4 = ismember(ddsgenesmatS4,recongeneids);
diffindS4 = find(diffgeneindS4==1); 
RECONddsgenesS4 = ddsgenesS4(diffindS4,:); 

% HI vs S5
ddsgenesS5 = readtable('DEGs/ddsgenesS5.csv');
ddsgenesidS5 = ddsgenesS5(:,1);
ddsgenesmatS5 = table2array(ddsgenesidS5);
diffgeneindS5 = ismember(ddsgenesmatS5,recongeneids);
diffindS5 = find(diffgeneindS5==1); 
RECONddsgenesS5 = ddsgenesS5(diffindS5,:); 

% HI vs WY
ddsgenesWY = readtable('DEGS/ddsgenes_hI_WY_v2.csv');
ddsgenesidWY = ddsgenesWY(:,1);
ddsgenesmatWY = table2array(ddsgenesidWY);
diffgeneindWY = ismember(ddsgenesmatWY,recongeneids);
diffindWY = find(diffgeneindWY==1); 
RECONddsgenesWY = ddsgenesWY(diffindWY,:); 


% HI vs Vehicle
ddsgenesVY = readtable('DEGS/ddsgenes_hI_vehicle_v2.csv');
ddsgenesidVY = ddsgenesVY(:,1);
ddsgenesmatVY = table2array(ddsgenesidVY);
diffgeneindVY = ismember(ddsgenesmatVY,recongeneids);
diffindVY = find(diffgeneindVY==1); 
RECONddsgenesVeh = ddsgenesVY(diffindVY,:); 

%% Generate list of up and downregulated genes for each pairing
% Uses a helper function and associated each gene with it's Log2FC. Make
% sure to specify your log2FC threshold (last argument in the function)

log2FC_t = 1; %By default we use log2FC threshold of 1, but can change

%S6 vs HI
[offreactionsS6, kappaS6] = process_downregulated_genes(RECONddsgenes, recongeneids, model0, log2FC_t);
[onreactionsS6, rhoS6] = process_upregulated_genes(RECONddsgenes, recongeneids, model0, log2FC_t);

%S6 good vs HI
[offreactionsS6g, kappaS6g] = process_downregulated_genes(RECONddsgenes6g, recongeneids, model0, log2FC_t);
[onreactionsS6g, rhoS6g] = process_upregulated_genes(RECONddsgenes6g, recongeneids, model0, log2FC_t);

%S6 bad vs HI
[offreactionsS6b, kappaS6b] = process_downregulated_genes(RECONddsgenes6b, recongeneids, model0, log2FC_t);
[onreactionsS6b, rhoS6b] = process_upregulated_genes(RECONddsgenes6b, recongeneids, model0, log2FC_t);

%S0 vs HI
[offreactionsS0, kappaS0] = process_downregulated_genes(RECONddsgenesS0, recongeneids, model0, log2FC_t);
[onreactionsS0, rhoS0] = process_upregulated_genes(RECONddsgenesS0, recongeneids, model0, log2FC_t);

%S1 vs HI
[offreactionsS1, kappaS1] = process_downregulated_genes(RECONddsgenesS1, recongeneids, model0, log2FC_t);
[onreactionsS1, rhoS1] = process_upregulated_genes(RECONddsgenesS1, recongeneids, model0, log2FC_t);

%S2 vs HI
[offreactionsS2, kappaS2] = process_downregulated_genes(RECONddsgenesS2, recongeneids, model0, log2FC_t);
[onreactionsS2, rhoS2] = process_upregulated_genes(RECONddsgenesS2, recongeneids, model0, log2FC_t);

%S3 vs HI
[offreactionsS3, kappaS3] = process_downregulated_genes(RECONddsgenesS3, recongeneids, model0, log2FC_t);
[onreactionsS3, rhoS3] = process_upregulated_genes(RECONddsgenesS3, recongeneids, model0, log2FC_t);

%S4 vs HI
[offreactionsS4, kappaS4] = process_downregulated_genes(RECONddsgenesS4, recongeneids, model0, log2FC_t);
[onreactionsS4, rhoS4] = process_upregulated_genes(RECONddsgenesS4, recongeneids, model0, log2FC_t);

%S5 vs  HI
[offreactionsS5, kappaS5] = process_downregulated_genes(RECONddsgenesS5, recongeneids, model0, log2FC_t);
[onreactionsS5, rhoS5] = process_upregulated_genes(RECONddsgenesS5, recongeneids, model0, log2FC_t);

%S6WY vs HI
[offreactionsS6_WY, kappaS6_WY] = process_downregulated_genes(RECONddsgenesWY, recongeneids, model0, log2FC_t);
[onreactionsS6_WY, rhoS6_WY] = process_upregulated_genes(RECONddsgenesWY, recongeneids, model0, log2FC_t);

%S6Veh vs HI
[offreactionsS6_Veh, kappaS6_Veh] = process_downregulated_genes(RECONddsgenesVeh, recongeneids, model0, log2FC_t);
[onreactionsS6_Veh, rhoS6_Veh] = process_upregulated_genes(RECONddsgenesVeh, recongeneids, model0, log2FC_t);

%% Convert gene names to reactions while keeping log2FC.

% Uses a helper script to pre convert genes to reactions, keeping the
% associated log2FC. If one reaction is affected by multiple genes, keep
% the lower log2FC value. Also, kappa needs to be positive values, not
% negative log2FC, so we use the absolute value here.

% Because we're using uniform weighting, the aggregation method (currently
% set to 'min') doesn't mean anything. This would be used if we decide to
% try and implement gene-specific log2FC

[onreactionsS6_r, rhoS6_r] = mapGenesToReactions(model0, onreactionsS6, rhoS6, 'min');
[offreactionsS6_r, kappaS6_r] = mapGenesToReactions(model0, offreactionsS6, abs(kappaS6), 'min');

[onreactionsS6g_r, rhoS6g_r] = mapGenesToReactions(model0, onreactionsS6g, rhoS6g, 'min');
[offreactionsS6g_r, kappaS6g_r] = mapGenesToReactions(model0, offreactionsS6g, abs(kappaS6g), 'min');

[onreactionsS6b_r, rhoS6b_r] = mapGenesToReactions(model0, onreactionsS6b, rhoS6b, 'min');
[offreactionsS6b_r, kappaS6b_r] = mapGenesToReactions(model0, offreactionsS6b, abs(kappaS6b), 'min');

[onreactionsS0_r, rhoS0_r] = mapGenesToReactions(model0, onreactionsS0, rhoS0, 'min');
[offreactionsS0_r, kappaS0_r] = mapGenesToReactions(model0, offreactionsS0, abs(kappaS0), 'min');

[onreactionsS1_r, rhoS1_r] = mapGenesToReactions(model0, onreactionsS1, rhoS1, 'min');
[offreactionsS1_r, kappaS1_r] = mapGenesToReactions(model0, offreactionsS1, abs(kappaS1), 'min');

[onreactionsS2_r, rhoS2_r] = mapGenesToReactions(model0, onreactionsS2, rhoS2, 'min');
[offreactionsS2_r, kappaS2_r] = mapGenesToReactions(model0, offreactionsS2, abs(kappaS2), 'min');

[onreactionsS3_r, rhoS3_r] = mapGenesToReactions(model0, onreactionsS3, rhoS3, 'min');
[offreactionsS3_r, kappaS3_r] = mapGenesToReactions(model0, offreactionsS3, abs(kappaS3), 'min');

[onreactionsS4_r, rhoS4_r] = mapGenesToReactions(model0, onreactionsS4, rhoS4, 'min');
[offreactionsS4_r, kappaS4_r] = mapGenesToReactions(model0, offreactionsS4, abs(kappaS4), 'min');

[onreactionsS5_r, rhoS5_r] = mapGenesToReactions(model0, onreactionsS5, rhoS5, 'min');
[offreactionsS5_r, kappaS5_r] = mapGenesToReactions(model0, offreactionsS5, abs(kappaS5), 'min');

[onreactionsS6_WY_r, rhoS6_WY_r] = mapGenesToReactions(model0, onreactionsS6_WY, rhoS6_WY, 'min');
[offreactionsS6_WY_r, kappaS6_WY_r] = mapGenesToReactions(model0, offreactionsS6_WY, abs(kappaS6_WY), 'min');

[onreactionsS6_Veh_r, rhoS6_Veh_r] = mapGenesToReactions(model0, onreactionsS6_Veh, rhoS6_Veh, 'min');
[offreactionsS6_Veh_r, kappaS6_Veh_r] = mapGenesToReactions(model0, offreactionsS6_Veh, abs(kappaS6_Veh), 'min');

%% Obtain fluxes for each stage

%Calls the constrain_flux_regulation_inconsistencies_V2 function to do the
%actual flux analysis. Note that this is an updated version from Sriram's
%lab that incorporates softer constraints for minimized reactions. The
%syntax for the function is as follows:

% OUTPUT: [flux_output, obj_function value, solver_obj, list of
% inconsistences, modified_model]

%For output, we care about the flux output and the obj_function value

% INPUT: (model, upreg_genes/rxn, downreg_genes/rxn, kappa, rho, epsilon,
% epsilon2, mode, minfluxflag)

%For input, epsilon and epsilon2 should be blank so that they will use the
%default values

% Mode = 1 if input is
%list of reactions (prior conversions), Mode = 0 is for gene inputs. 

% If we use gene inputs, we CANNOT use individual kappa and rhos for
%each gene due to potential mismatch. Will need to convert to reactions
%first with proper mapping, and also proper scaling on the log2FCs.

minfluxflag = 1; %set this to 1 for parsiminous FBA
mode = 1; %We can manually set mode to 1 to ensure it uses reactions

%Change these to whatever uniform weight you want to use
u_rho = 1;
u_kappa = 0.001;

% So for all of these simulations, note that we feed "[]" into mode,
% meaning that variable will be empty. This causes CFR to default to mode =
% 1, meaning it will use rxns. We also use defaults for epsilons

%S6 all
fprintf('Performing FBA on S6 -all \n');
[fluxr16a, growthr16a, objectiver16a, inconsistencies6, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6_r, offreactionsS6_r, u_kappa, u_rho, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better

%S6 good 
fprintf('Performing FBA on S6 -good \n');
[fluxr16g, growthr16g, objectiver16g, inconsistencies6g, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6g_r, offreactionsS6g_r, u_kappa, u_rho, [],[],[], minfluxflag); 

%S6 bad
fprintf('Performing FBA on S6 -bad \n');
[fluxr16b, growthr16b, objectiver16b, inconsistencies6b, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6b_r, offreactionsS6b_r, u_kappa, u_rho, [],[],[], minfluxflag); 

%S0
fprintf('Performing FBA on S0 \n');
[fluxr10, growthr10, objectiver10, inconsistencies0, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS0_r, offreactionsS0_r, u_kappa, u_rho, [],[],[], minfluxflag);

%S1
fprintf('Performing FBA on S1 \n');
[fluxr11, growthr11, objectiver11, inconsistencies1, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS1_r, offreactionsS1_r, u_kappa, u_rho, [],[],[], minfluxflag);

%S2
fprintf('Performing FBA on S2 \n');
[fluxr12, growthr12, objectiver12, inconsistencies2, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS2_r, offreactionsS2_r, u_kappa, u_rho, [],[],[], minfluxflag);

%S3
fprintf('Performing FBA on S3 \n');
[fluxr13, growthr13, objectiver13, inconsistencies3, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS3_r, offreactionsS3_r, u_kappa, u_rho, [],[],[], minfluxflag);

%S4
fprintf('Performing FBA on S4 \n');
[fluxr14, growthr14, objectiver14, inconsistencies4, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS4_r, offreactionsS4_r, u_kappa, u_rho, [],[],[], minfluxflag);

%S5
fprintf('Performing FBA on S5 \n');
[fluxr15, growthr15, objectiver15, inconsistencies5, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS5_r, offreactionsS5_r, u_kappa, u_rho, [],[],[], minfluxflag);

%S6 WY treated
fprintf('Performing FBA on WY \n');
[fluxr16WY, growthr16WY, objectiver16WY, inconsistenciesWY, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6_WY_r, offreactionsS6_WY_r, u_kappa, u_rho, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better

%S6 Vehicle treated
fprintf('Performing FBA on Vehicle \n');
[fluxr16Veh, growthr16Veh, objectiver16Veh, inconsistencies6Veh, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6_Veh_r, offreactionsS6_Veh_r, u_kappa, u_rho, [],[],[], minfluxflag); 

%HI - just use a non regulated FBA, since everything else is relative to it
onblank = [];
offblank = [];
kappahi = 0.001;
rhohi = 1;

fprintf('Performing FBA on HI \n');
[fluxr1hi, growthr1hi, objectiver1hi, inconsistenciesh, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onblank, offblank, kappahi, rhohi, [],[],[],minfluxflag);

%% Create table of all reactions with flux rates per stage
fluxtab = table(fluxr10, fluxr11, fluxr12, fluxr13, fluxr14, fluxr15,...
    fluxr16a, fluxr1hi); %use this for all stages

fluxtab6 = table(fluxr16a,fluxr16g, fluxr16b, fluxr1hi); %this is for good vs bad comparisons

fluxtab6gb = table(fluxr16g, fluxr16b, fluxr1hi);

fluxtabWY = table(fluxr16WY, fluxr16Veh, fluxr1hi); %use this WY treatment

fluxtab22 = table(fluxr10, fluxr11, fluxr12, fluxr13, fluxr14, fluxr15,...
    fluxr16g, fluxr1hi); %use this for all stages with 6 good instead of 6a

fluxtab.Properties.VariableNames = ["S0","S1","S2","S3","S4","S5","S6","HI"];
fluxtab6.Properties.VariableNames = ["S6","S6 good","S6 bad","HI"];
fluxtab6gb.Properties.VariableNames = ["S6 good", "S6 bad", "HI"];
fluxtabWY.Properties.VariableNames = ["WY","Vehicle","HI"];
fluxtab22.Properties.VariableNames = ["S0","S1","S2","S3","S4","S5","S6g","HI"];

%% Filter out reactions with no activity (all zeros)
% Convert to array for easier manipulation
fluxtab_array = table2array(fluxtab);
fluxtab6_array = table2array(fluxtab6);
fluxtab6gb_array = table2array(fluxtab6gb);
fluxtabWY_array = table2array(fluxtabWY);
fluxtab22_array = table2array(fluxtab22);

% Option 1: Remove rows where ALL values are zero
active_reactions = any(fluxtab_array ~= 0, 2);
fluxtab_filtered = fluxtab(active_reactions, :);

active_reactions6 = any(fluxtab6_array ~= 0, 2);
fluxtab6_filtered = fluxtab6(active_reactions6, :);

active_reactions6gb = any(fluxtab6gb_array ~= 0, 2);
fluxtab6gb_filtered = fluxtab6gb(active_reactions6gb, :);

active_reactionsWY = any(fluxtabWY_array ~= 0, 2);
fluxtab_filteredWY = fluxtabWY(active_reactionsWY, :);

active_reactions22 = any(fluxtab22_array ~= 0, 2);
fluxtab_filtered22 = fluxtab22(active_reactions22, :);


% Display how many reactions were filtered out
fprintf('Reactions filtered from fluxtab: %d out of %d\n', sum(~active_reactions), height(fluxtab));
fprintf('Reactions filtered from fluxtab6: %d out of %d\n', sum(~active_reactions6), height(fluxtab6));
fprintf('Reactions filtered from fluxtab6gb: %d out of %d\n', sum(~active_reactions6gb), height(fluxtab6gb));
fprintf('Reactions filtered from fluxtabWY: %d out of %d\n', sum(~active_reactionsWY), height(fluxtabWY));
fprintf('Reactions filtered from fluxtab22: %d out of %d\n', sum(~active_reactions22), height(fluxtab22));
%% PCA on flux values

% All stages comparison - USE FILTERED DATA
fluxtab_2 = table2array(fluxtab_filtered)'; % transpose the array for PCA!
[fluxcoeff, fluxscores, ~, ~, explained] = pca(fluxtab_2);
comp1scores = fluxscores(:,1);
comp2scores = fluxscores(:,2); 

colors = [
    0.5 0.5 0.5   % S0 - gray
    1 1 0         % S1 - yellow
    0 1 0         % S2 - green
    1 0 0         % S3 - red
    1 0 1         % S4 - magenta
    0 1 1         % S5 - cyan
    0 0 1         % S6 - blue
    0 0 0         % HI - black
    ];

figure(1)
hold on
labels = {'S0','S1','S2','S3','S4','S5','S6','HI'};

x = comp1scores;
y = comp2scores;

h = gobjects(numel(x),1); % create empty handle array
for i = 1:numel(x)
    h(i) = scatter(x(i), y(i), 100, colors(i,:), 'filled');
end
legend(h, labels)

title('PCA - Active Reactions Only')
xlabel('PC1')
ylabel('PC2')
hold off

%Just human and 6 all, good and bad - USE FILTERED DATA
fluxtab6_2 = table2array(fluxtab6_filtered)';
[fluxcoeff6, fluxscores6, ~, ~, explained6] = pca(fluxtab6_2);
comp1scores6 = fluxscores6(:,1);
comp2scores6 = fluxscores6(:,2);

colors = [
    0 0 1         % S6 - blue
    1 1 0         % S6 good - yellow
    0 1 0         % S6 bad - green
    0 0 0         % HI - black
    ];

figure(2)
hold on
labels = {'S6','S6 good', 'S6 bad','HI'};
x = comp1scores6;
y = comp2scores6;

h = gobjects(numel(x),1); % create empty handle array
for i = 1:numel(x)
    h(i) = scatter(x(i), y(i), 100, colors(i,:), 'filled');
end
legend(h, labels)
title('PCA - Active Reactions Only')
xlabel('PC1')
ylabel('PC2')
hold off

%Just human and S6 good and bad - USE FILTERED DATA
fluxtab6gb_2 = table2array(fluxtab6gb_filtered)';
[fluxcoeff6gb, fluxscores6gb, ~, ~, explained6gb] = pca(fluxtab6gb_2);
comp1scores6gb = fluxscores6gb(:,1);
comp2scores6gb = fluxscores6gb(:,2);

colors = [
    0 0 1         % S6 good - blue
    0 1 0         % S6 bad - green
    0 0 0         % HI - black
    ];

figure(3)
hold on
labels = {'S6 good', 'S6 bad','HI'};
x = comp1scores6gb;
y = comp2scores6gb;

h = gobjects(numel(x),1); % create empty handle array
for i = 1:numel(x)
    h(i) = scatter(x(i), y(i), 100, colors(i,:), 'filled');
end
legend(h, labels)
title('PCA - Active Reactions Only')
xlabel('PC1')
ylabel('PC2')
hold off

% All stages comparison using S6g - USE FILTERED DATA
fluxtab_WY = table2array(fluxtab_filteredWY)'; % transpose the array for PCA!
[fluxcoeffWY, fluxscoresWY, ~, ~, explainedWY] = pca(fluxtab_WY);
comp1scoresWY = fluxscoresWY(:,1);
comp2scoresWY = fluxscoresWY(:,2); 

colors = [
    1 0 1         % WY - magenta
    0 1 1         % Vehicle - cyan
    0 0 0         % HI - black
    ];


figure(4)
hold on
labels = {'WY','Vehicle','HI'};

x = comp1scoresWY;
y = comp2scoresWY;

h = gobjects(numel(x),1); % create empty handle array
for i = 1:numel(x)
    h(i) = scatter(x(i), y(i), 100, colors(i,:), 'filled');
end
legend(h, labels)

title('PCA - Active Reactions Only')
xlabel('PC1')
ylabel('PC2')
hold off

% All stages comparison with S6g in place of S6a - USE FILTERED DATA
fluxtab_22 = table2array(fluxtab_filtered22)'; % transpose the array for PCA!
[fluxcoeff22, fluxscores22, ~, ~, explained22] = pca(fluxtab_22);
comp1scores22 = fluxscores22(:,1);
comp2scores22 = fluxscores22(:,2); 

colors = [
    0.5 0.5 0.5   % S0 - gray
    1 1 0         % S1 - yellow
    0 1 0         % S2 - green
    1 0 0         % S3 - red
    1 0 1         % S4 - magenta
    0 1 1         % S5 - cyan
    0 0 1         % S6 - blue
    0 0 0         % HI - black
    ];

figure(5)
hold on
labels = {'S0','S1','S2','S3','S4','S5','S6g','HI'};

x = comp1scores22;
y = comp2scores22;

h = gobjects(numel(x),1); % create empty handle array
for i = 1:numel(x)
    h(i) = scatter(x(i), y(i), 100, colors(i,:), 'filled');
end
legend(h, labels)

title('PCA - Active Reactions Only')
xlabel('PC1')
ylabel('PC2')
hold off

%create tables for easy data export
PCA_stages = table(comp1scores, comp2scores, 'RowNames', {'S0', 'S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'HI'});
PCA_s6gb = table(comp1scores6gb, comp2scores6gb, 'RowNames', {'S6good','S6bad', 'HI'});
PCA_wy = table(comp1scoresWY, comp2scoresWY, 'RowNames', {'WY','Vehicle','HI'});
PCA_stages_2 = table(comp1scores22, comp2scores22, 'RowNames', {'S0', 'S1', 'S2', 'S3', 'S4', 'S5', 'S6g', 'HI'});
PCA_explained = table(explained(1:2), explained6gb(1:2), explainedWY(1:2), explained22(1:2), 'RowNames', {'PC1', 'PC2'}, ...
    'VariableNames', {'Stages', 'S6_gb', 'WY', 'Stages2'});

excelfile = 'output/iHuman_PCA.xlsx';
writetable(PCA_stages, excelfile, 'Sheet', 'Sheet1', 'WriteRowNames', true);
writetable(PCA_s6gb, excelfile, 'Sheet', 'Sheet2', 'WriteRowNames', true);
writetable(PCA_wy, excelfile, 'Sheet', 'Sheet3', 'WriteRowNames', true);
writetable(PCA_stages_2, excelfile, 'Sheet', 'Sheet4', 'WriteRowNames', true);
writetable(PCA_explained, excelfile, 'Sheet', 'Sheet5', 'WriteRowNames', true);
%% Fix the subsystems
% Handle both nested and non-nested subsystem formats
for i = 1:length(model0.subSystems)
    if iscell(model0.subSystems{i})
        % If subsystem is a cell array, clean each entry
        model0.subSystems{i} = strtrim(model0.subSystems{i});
    else
        % If it's a string, clean it directly
        model0.subSystems{i} = strtrim(model0.subSystems{i});
    end
end
