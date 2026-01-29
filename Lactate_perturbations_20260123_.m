%% Metabolic modeling of lactate perturbations on S6 with uniform weights

% CHANGELOG:
% Last updated on 20260123 by Matt Tan (MLT)

% Adapted from the v2 uniform weights code to assess lactate perturbations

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
%RECON1analysis_2024_03_07.m file. This particular version is derived from
%RECON1analysis_20250929_baseline_MLT_v2.m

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
initCobraToolbox %load COBRA
end

selpath = uigetdir('','Select the directory with all of your files'); %select directory containing your files
cd(selpath); %make that directory the current directory

%% Load model and generate gene-rxn rules to convert genes to rxns
load('RECON1.mat'); %load rconstruction
model = RECON1;

model = generateRules(model); %Need to convert the gene-rxn rules

%% CHANGE OBJECTIVE
%Set ATP production as objective function
modelATP = addExchangeRxn(model,{'atp_c'},0,100); 
   modelATP.c(find(modelATP.c)) = 0; % sets any other objective to 0
   modelATP.c(end) = 1;
fprintf('Objective set to: %s\n', modelATP.rxns{modelATP.c ~= 0});

%ALTERNATIVE TO ADD IN ATP HYDROLYSIS. 
%model = addReaction(model, 'ATP_hydrolysis', ...
%    'reactionFormula', 'atp_c + h2o_c -> adp_c + pi_c + h_c', ...
%    'geneRule', '', ...
%   'lowerBound', 0, ...
%    'upperBound', 1000);
%modelATP = changeObjective(model, 'ATP_hydrolysis');

%fprintf('Objective set to: %s\n', modelATP.rxns{modelATP.c ~= 0});

%% Remove zero expressed genes

%Load file with gene ids of zero expessed genes
zerogeneids = readtable('zerogenes.csv'); %This is important, should be a list of zero expressed genes incorporating ALL YOUR DEG CONDITIONS
zeroidsmat = table2array(zerogeneids);
zeroidsmat(isnan(zeroidsmat)) = [];
recongeneids = regexprep(RECON1.genes, '_\S*$', ''); %Remove compartment notation for matching
recongeneids = str2double(recongeneids); %We now have a list of genes from the model in a double format!
zeroidind = ismember(recongeneids,zeroidsmat); 
zeroinds = find(zeroidind ==1); %Find indices for 0 genes
RECON0genes = RECON1.genes(zeroinds); %Generate list of 0 expressed genes

%Model 0 is our new model with zero expressed genes deleted
[model0, hasEffect0, constrRxnNames0, deletedGenes0] = deleteModelGenes(modelATP, RECON0genes); 
fprintf('Deleted %d genes\n', length(deletedGenes0));
fprintf('Affected %d reactions\n', sum(hasEffect0));

% Rebuild gene ID list from the modified model
recongeneids = regexprep(model0.genes, '_\S*$', '');
recongeneids = str2double(recongeneids);

%% SET DEFAULT BOUNDS AND EXCHANGE REACTION CONSTRAINTS
%Change the lowerbounds to a negative number to represent uptake from the
%media. Positive numbers here would indicate secretion. To completely open
%up (unrestrict) nutrient uptake, set lowerbound to something high (like
%negative 1000).

model0 = default_bounds_nickles(model0); % these are bounds used by Nickels
%model0 = set_exchange_bounds(model0); %these are our previous bounds


%% Load differentially expressed genes from DESeq2
% Load DEGs, and find which genes actually exist in the model. Note that we
% are using a p value cutoff of 0.01 (previous HI vs S6 used 0.05 for some
% reason).

% HI vs S6
ddsgenes = readtable('ddsgenes_v2.csv'); % Updated DEGs, p-val 0.01 cutoff
ddsgenesid = ddsgenes(:,1);
ddsgenesmat = table2array(ddsgenesid);
diffgeneind = ismember(ddsgenesmat,recongeneids); %Make sure our genes actually exist in the model
diffind = find(diffgeneind==1); %Find indices of dds table for differentially expressed genes in the model
RECONddsgenes = ddsgenes(diffind,:); %New table of DESeq output for genes in model

% HI vs S6 good
ddsgenes6g = readtable('ddsgenesS6good.csv');
ddsgenesid6g = ddsgenes6g(:,1);
ddsgenesmat6g = table2array(ddsgenesid6g);
diffgeneind6g = ismember(ddsgenesmat6g,recongeneids);
diffind6g = find(diffgeneind6g==1); %Find indices of dds table for differentially expressed genes in the model
RECONddsgenes6g = ddsgenes6g(diffind6g,:); %New table of DESeq output for genes in model

% HI vs S6 bad
ddsgenes6b = readtable('ddsgenesS6bad.csv');
ddsgenesid6b = ddsgenes6b(:,1);
ddsgenesmat6b = table2array(ddsgenesid6b);
diffgeneind6b = ismember(ddsgenesmat6b,recongeneids);
diffind6b = find(diffgeneind6b==1); %Find indices of dds table for differentially expressed genes in the model
RECONddsgenes6b = ddsgenes6b(diffind6b,:); %New table of DESeq output for genes in model

% HI vs S0
ddsgenesS0 = readtable('ddsgenesS0.csv');
ddsgenesidS0 = ddsgenesS0(:,1);
ddsgenesmatS0 = table2array(ddsgenesidS0);
diffgeneindS0 = ismember(ddsgenesmatS0,recongeneids);
diffindS0 = find(diffgeneindS0==1); 
RECONddsgenesS0 = ddsgenesS0(diffindS0,:); 

% HI vs S1
ddsgenesS1 = readtable('ddsgenesS1.csv');
ddsgenesidS1 = ddsgenesS1(:,1);
ddsgenesmatS1 = table2array(ddsgenesidS1);
diffgeneindS1 = ismember(ddsgenesmatS1,recongeneids);
diffindS1 = find(diffgeneindS1==1); 
RECONddsgenesS1 = ddsgenesS1(diffindS1,:); 

% HI vs S2
ddsgenesS2 = readtable('ddsgenesS2.csv');
ddsgenesidS2 = ddsgenesS2(:,1);
ddsgenesmatS2 = table2array(ddsgenesidS2);
diffgeneindS2 = ismember(ddsgenesmatS2,recongeneids);
diffindS2 = find(diffgeneindS2==1); 
RECONddsgenesS2 = ddsgenesS2(diffindS2,:); 

% HI vs S3
ddsgenesS3 = readtable('ddsgenesS3_v2.csv');
ddsgenesidS3 = ddsgenesS3(:,1);
ddsgenesmatS3 = table2array(ddsgenesidS3);
diffgeneindS3 = ismember(ddsgenesmatS3,recongeneids);
diffindS3 = find(diffgeneindS3==1); 
RECONddsgenesS3 = ddsgenesS3(diffindS3,:); 

% HI vs S4
ddsgenesS4 = readtable('ddsgenesS4.csv');
ddsgenesidS4 = ddsgenesS4(:,1);
ddsgenesmatS4 = table2array(ddsgenesidS4);
diffgeneindS4 = ismember(ddsgenesmatS4,recongeneids);
diffindS4 = find(diffgeneindS4==1); 
RECONddsgenesS4 = ddsgenesS4(diffindS4,:); 

% HI vs S5
ddsgenesS5 = readtable('ddsgenesS5.csv');
ddsgenesidS5 = ddsgenesS5(:,1);
ddsgenesmatS5 = table2array(ddsgenesidS5);
diffgeneindS5 = ismember(ddsgenesmatS5,recongeneids);
diffindS5 = find(diffgeneindS5==1); 
RECONddsgenesS5 = ddsgenesS5(diffindS5,:); 

% HI vs WY
ddsgenesWY = readtable('ddsgenes_hI_WY.csv');
ddsgenesidWY = ddsgenesWY(:,1);
ddsgenesmatWY = table2array(ddsgenesidWY);
diffgeneindWY = ismember(ddsgenesmatWY,recongeneids);
diffindWY = find(diffgeneindWY==1); 
RECONddsgenesWY = ddsgenesWY(diffindWY,:); 

% HI vs Vehicle
ddsgenesVY = readtable('ddsgenes_hI_vehicle.csv');
ddsgenesidVY = ddsgenesVY(:,1);
ddsgenesmatVY = table2array(ddsgenesidVY);
diffgeneindVY = ismember(ddsgenesmatVY,recongeneids);
diffindVY = find(diffgeneindVY==1); 
RECONddsgenesVY = ddsgenesVY(diffindVY,:); 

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

%% Generate models for lactate perturbation

% Blocking lactate dehydrogenase by setting bounds to 0. Use this as a
% model during the FBA with S6 upregulated/downregulated genes
model_L = model0;
model_L = changeRxnBounds(model_L,'LDH_L',0,'b'); %block lactate dehydrogenase
model_L = changeRxnBounds(model_L,'LDH_Lm',0,'b'); %block lactate dehydrogenase

% Adding the lactate dehydrogenase gene to downregulated gene list
LDHAgene = {'3939_AT1'};
offreactionsS6_LDHg = [offreactionsS6; LDHAgene];
kappaS6_LDHg = [kappaS6; -2];
[offreactionsS6_LDHg_r, kappaS6_LDHg_r] = mapGenesToReactions(model0, offreactionS6_LDHg, abs(kappaS6_LDHg), 'min');

% Adding lactate dehydrogenase to downregulated rxns
offreactionsS6_LDH_r = offreactionsS6_r;
offreactionsS6_LDH_r = [offreactionsS6_LDH_r; {'LDH_L'}; {'LDH_Lm'}];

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
mode = 1; %Better to set this manually for each FBA.

%Change these to whatever uniform weight you want to use
u_rho = 1;
u_kappa = 0.001;

%S6 all 
[fluxr16a, growthr16a, objectiver16a, inconsistencies6, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6_r, offreactionsS6_r, u_kappa, u_rho, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better

%S6 good 
[fluxr16g, growthr16g, objectiver16g, inconsistencies6g, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6g_r, offreactionsS6g_r, u_kappa, u_rho, [],[],[], minfluxflag); 

%S6 bad 
[fluxr16b, growthr16b, objectiver16b, inconsistencies6b, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6b_r, offreactionsS6b_r, u_kappa, u_rho, [],[],[], minfluxflag); 

%S0
[fluxr10, growthr10, objectiver10, inconsistencies0, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS0_r, offreactionsS0_r, u_kappa, u_rho, [],[],[], minfluxflag);

%S1
[fluxr11, growthr11, objectiver11, inconsistencies1, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS1_r, offreactionsS1_r, u_kappa, u_rho, [],[],[], minfluxflag);

%S2
[fluxr12, growthr12, objectiver12, inconsistencies2, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS2_r, offreactionsS2_r, u_kappa, u_rho, [],[],[], minfluxflag);

%S3
[fluxr13, growthr13, objectiver13, inconsistencies3, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS3_r, offreactionsS3_r, u_kappa, u_rho, [],[],[], minfluxflag);

%S4
[fluxr14, growthr14, objectiver14, inconsistencies4, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS4_r, offreactionsS4_r, u_kappa, u_rho, [],[],[], minfluxflag);

%S5
[fluxr15, growthr15, objectiver15, inconsistencies5, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS5_r, offreactionsS5_r, u_kappa, u_rho, [],[],[], minfluxflag);

%S6 LDH_L downregulated
[fluxr16aLD, growthr16aLD, objectiver16aLD, inconsistencies6LD, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6_r, offreactionsS6_LDH_r, u_kappa, u_rho, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better

%S6 LDH_L gene downregulation
[fluxr16aLDg, growthr16aLDg, objectiver16aLDg, inconsistencies6LDg, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6_r, offreactionsS6_LDHg_r, u_kappa, u_rho, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better

%S6 LDH blocked completely
[fluxr16al, growthr16al, objectiver16al, inconsistencies6l, modelpost] = constrain_flux_regulation_inconsistencies_V2(model_L,... 
    onreactionsS6_r, offreactionsS6_r, u_kappa, u_rho, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better

%HI - just use a non regulated FBA, since everything else is relative to it
onblank = [];
offblank = [];
kappahi = 0.001;
rhohi = 1;

[fluxr1hi, growthr1hi, objectiver1hi, inconsistenciesh, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onblank, offblank, kappahi, rhohi, [],[],[],minfluxflag);

%% Create table of all reactions with flux rates per stage
fluxtab = table(fluxr10, fluxr11, fluxr12, fluxr13, fluxr14, fluxr15,...
    fluxr16a, fluxr1hi); %use this for all stages

fluxtab6 = table(fluxr16a,fluxr16g, fluxr16b, fluxr1hi); %this is for good vs bad comparisons

fluxtab6gb = table(fluxr16g, fluxr16b, fluxr1hi);

fluxtab.Properties.VariableNames = ["S0","S1","S2","S3","S4","S5","S6","HI"];
fluxtab6.Properties.VariableNames = ["S6","S6 good","S6 bad","HI"];
fluxtab6gb.Properties.VariableNames = ["S6 good", "S6 bad", "HI"];

%% Filter out reactions with no activity (all zeros)
% Convert to array for easier manipulation
fluxtab_array = table2array(fluxtab);
fluxtab6_array = table2array(fluxtab6);
fluxtab6gb_array = table2array(fluxtab6gb);

% Option 1: Remove rows where ALL values are zero
active_reactions = any(fluxtab_array ~= 0, 2);
fluxtab_filtered = fluxtab(active_reactions, :);

active_reactions6 = any(fluxtab6_array ~= 0, 2);
fluxtab6_filtered = fluxtab6(active_reactions6, :);

active_reactions6gb = any(fluxtab6gb_array ~= 0, 2);
fluxtab6gb_filtered = fluxtab6gb(active_reactions6gb, :);

% Display how many reactions were filtered out
fprintf('Reactions filtered from fluxtab: %d out of %d\n', sum(~active_reactions), height(fluxtab));
fprintf('Reactions filtered from fluxtab6: %d out of %d\n', sum(~active_reactions6), height(fluxtab6));
fprintf('Reactions filtered from fluxtab6gb: %d out of %d\n', sum(~active_reactions6gb), height(fluxtab6gb));

%% PCA on flux values

% All stages comparison - USE FILTERED DATA
fluxtab_2 = table2array(fluxtab_filtered)';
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

%% Create table of all reactions with flux rates per stage
fluxtab6l = table(fluxr16a, fluxr16aLD, fluxr16aLDg, fluxr16al, fluxr1hi); %this is LDH_L comparison
fluxtab6l.Properties.VariableNames = ["S6","S6 LDH rxn", "S6 LDH gene","S6 LDH block", "HI"];

fluxtab6l_array = table2array(fluxtab6l);

active_reactions6l = any(fluxtab6l_array ~= 0, 2);
fluxtab6l_filtered = fluxtab6l(active_reactions6l, :);
fprintf('Reactions filtered from fluxtab6l: %d out of %d\n', sum(~active_reactions6l), height(fluxtab6l));

%Just human and 6 all, LDHi - USE FILTERED DATA
fluxtab6l_2 = table2array(fluxtab6l_filtered)';
[fluxcoeff6l, fluxscores6l, ~, ~, explained6l] = pca(fluxtab6l_2);
comp1scores6l = fluxscores6l(:,1);
comp2scores6l = fluxscores6l(:,2);

colors = [
    0 0 1         % S6 - blue
    0 1 0         % S6 LDH rxn down - green
    1 0 0         % S6 LDH gene down - red
    1 0 1         % S6 LDH rxn block - magenta
    0 0 0         % HI - black
    ];

figure(2)
hold on
labels = {'S6','S6 LDH rxn down','S6 LDH gene down', 'S6 LDH blocked', 'HI'};
x = comp1scores6l;
y = comp2scores6l;

h = gobjects(numel(x),1); % create empty handle array
for i = 1:numel(x)
    h(i) = scatter(x(i), y(i), 100, colors(i,:), 'filled');
end
legend(h, labels)
title('PCA - Active Reactions Only')
xlabel('PC1')
ylabel('PC2')
hold off

%% Corrected version of knock in screen
fprintf('Running knock-in screen for %d OFF reactions...\n', length(offreactionsS6));

% Pre-allocate results (OUTSIDE loop)
flux6KI = zeros(length(model0.rxns), length(offreactionsS6));
growth6KI = zeros(length(offreactionsS6), 1);
objective6KI = zeros(length(offreactionsS6), 1);

% Run KI for each OFF reaction. Use parallel computing if possible
parfor i = 1:length(offreactionsS6) %change to 'for' if necessary
    
    fprintf('  Progress: %d/%d\n', i, length(offreactionsS6));
 
    
    % Create modified constraints: remove i-th reaction from OFF list
    offKI6 = offreactionsS6;
    offKI6(i) = [];
    
    kappaKI6 = kappaS6;
    kappaKI6(i) = [];  % ← FIX: Also remove from kappa
    
    % Convert the offreaction genes to actual reactions
    [offKI6_r, kappaKI6_r] = mapGenesToReactions(model0, offKI6, abs(kappaKI6), 'min');

    % Run with modified constraints
    [flux6KI(:,i), growth6KI(i), objective6KI(i),inconsistencies6KI, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,...
        onreactionsS6_r, offKI6_r, u_kappa, u_rho, [], [], [], minfluxflag);
end

%This works, consider using this function instead for the KI screening
%[flux6KI_t, growth6KI_t, objective6KI_t] = KI_screen_flux(model0, offreactionsS6, onreactionsS6, kappaS6, rhoS6, minfluxflag);
%% Analyze results in KI simulation

% Calculate flux changes relative to baseline
flux_changes = zeros(length(offreactionsS6), 1);
for i = 1:length(offreactionsS6)
    % How different is this KI from baseline?
    flux_changes(i) = norm(flux6KI(:,i) - fluxr16a);  % Euclidean distance
end

% Find KIs with largest impact
[~, impact_order] = sort(flux_changes, 'descend');

fprintf('\nTop 10 impactful KIs (largest flux changes):\n');
for i = 1:10
    ki_idx = impact_order(i);
    fprintf('  %d. %s: flux change = %.2f, ATP change = %.2f\n', ...
        i, offreactionsS6{ki_idx}, flux_changes(ki_idx), ...
        growth6KI(ki_idx) - growthr16a);
end

% Find KIs that restore HI-like state based off eluclidean distane
flux_to_HI = zeros(length(offreactionsS6), 1);
for i = 1:length(offreactionsS6)
    flux_to_HI(i) = norm(flux6KI(:,i) - fluxr1hi);
end

[~, rescue_order] = sort(flux_to_HI, 'ascend');  % Closest to HI

fprintf('\nTop 25 genes that restore HI-like flux:\n');
for i = 1:25
    ki_idx = rescue_order(i);
    fprintf('  %d. %s (Index %d): distance to HI = %.2f\n', ...
        i, offreactionsS6{ki_idx}, ki_idx, flux_to_HI(ki_idx));
end

% KIs that restore HI-like state based off correlation
correlations = zeros(length(offreactionsS6), 1);
for i = 1:length(offreactionsS6)
    correlations(i) = corr(flux6KI(:,i), fluxr1hi, 'rows','complete');
end

[sorted_corr, sort_idx_corr] = sort(correlations, 'descend');

fprintf('\nTop 25 knock-ins by Pearson correlation:\n');
for j = 1:25
    i = sort_idx_corr(j);
    fprintf('%2d. %s (corr = %.3f)\n', j, offreactionsS6{i}, correlations(i));
end

% Cosine similarity 

cosine_sims = zeros(length(offreactionsS6), 1);
for i = 1:length(offreactionsS6)
    cosine_sims(i) = dot(flux6KI(:,i), fluxr1hi) / (norm(flux6KI(:,i)) * norm(fluxr1hi));
end

[sorted_cos, sort_idx_cos] = sort(cosine_sims, 'descend');

fprintf('\nTop 25 knock-ins by Cosine similarity:\n');
for j = 1:25
    i = sort_idx_cos(j);
    fprintf('%2d. %s (cosine = %.3f)\n', j, offreactionsS6{i}, cosine_sims(i));
end

S6_KI_table = table(offreactionsS6, flux_to_HI, correlations, ...
    'VariableNames', {'Gene', 'Euclidean_Distance', 'Correlation'});

writetable(S6_KI_table, 'S6_KI_analysis.csv');
%% Analyze KI effects on specific reactions

% Define reactions of interest
target_reactions = {
    'ATPS4m',        % ATP synthase (mitochondrial)
    'GAPD',          % Glycolysis
    'G6PDH2r',       % PPP
    'CSm',           % Citric acid cycle (citrate synthase)
    'SUCD1m',        % Succinate dehydrogenase
    'AKGDm',         % Alpha-ketoglutarate dehydrogenase
    'PDHm',          % Pyruvate dehydrogenase
    'HEX1',          % Hexokinase (glucose phosphorylation)
    'PYK',           % Pyruvate kinase
    'LDH_L'          % Lactate dehydrogenase
    'EX_o2_e'        % Oxygen uptake
    'EX_glc__D_e'    % Glucose uptake
};

% Get reaction indices
target_indices = zeros(length(target_reactions), 1);
for i = 1:length(target_reactions)
    idx = find(strcmp(model0.rxns, target_reactions{i}));
    if ~isempty(idx)
        target_indices(i) = idx(1);
    else
        fprintf('Warning: Reaction %s not found\n', target_reactions{i});
    end
end
target_indices(target_indices == 0) = [];  % Remove not found reactions

% Extract baseline fluxes for target reactions
flux_S6_targets = fluxr16a(target_indices);
flux_HI_targets = fluxr1hi(target_indices);

% Calculate distances for each KI
fprintf('\n=== Analyzing Reaction-Specific KI Effects ===\n');

% Pre-allocate results for each target reaction
reaction_distances = zeros(length(target_indices), length(offreactionsS6));
reaction_improvements = zeros(length(target_indices), length(offreactionsS6));

for rxn_idx = 1:length(target_indices)
    target_rxn_model_idx = target_indices(rxn_idx);
    
    fprintf('\nAnalyzing %s...\n', model0.rxns{target_rxn_model_idx});
    
    % Baseline distance for this reaction
    baseline_dist = abs(flux_S6_targets(rxn_idx) - flux_HI_targets(rxn_idx));
    
    for ki = 1:length(offreactionsS6)
        % Distance after this KI
        ki_flux = flux6KI(target_rxn_model_idx, ki);
        ki_dist = abs(ki_flux - flux_HI_targets(rxn_idx));
        
        % Store results
        reaction_distances(rxn_idx, ki) = ki_dist;
        reaction_improvements(rxn_idx, ki) = baseline_dist - ki_dist;  % Positive = improvement
    end
    
    % Find best KIs for this reaction
    [~, best_kis] = sort(reaction_distances(rxn_idx, :), 'ascend');
    
    fprintf('Top 5 KIs for %s:\n', model0.rxns{target_rxn_model_idx});
    for i = 1:min(5, length(best_kis))
        ki_idx = best_kis(i);
        improvement_pct = (reaction_improvements(rxn_idx, ki_idx) / baseline_dist) * 100;
        fprintf('  %d. %s: distance=%.4f, improvement=%.1f%%\n', ...
                i, offreactionsS6{ki_idx}, ...
                reaction_distances(rxn_idx, ki_idx), improvement_pct);
    end
end
%% Corrected version of knock out screen
fprintf('Running knock-out screen for %d ON reactions...\n', length(onreactionsS6));

% Pre-allocate results (OUTSIDE loop)
flux6KO = zeros(length(model0.rxns), length(onreactionsS6));
growth6KO = zeros(length(onreactionsS6), 1);
objective6KO = zeros(length(onreactionsS6), 1);

% Run KI for each OFF reaction. Use parallel computing if possible
parfor i = 1:length(onreactionsS6) %change to 'for' if necessary
    
    fprintf('  Progress: %d/%d\n', i, length(onreactionsS6));
 
    
    % Create modified constraints: remove i-th reaction from OFF list
    onKO6 = onreactionsS6;
    onKO6(i) = [];
    
    rhoKO6 = rhoS6;
    rhoKO6(i) = [];  % ← FIX: Also remove from rho
    
    % Convert the onreaction genes to actual reactions
    [onKO6_r, rhoKO6_r] = mapGenesToReactions(model0, onKO6, rhoKO6, 'min');

    % Run with modified constraints
    [flux6KO(:,i), growth6KO(i), objective6KO(i),inconsistencies6KO, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,...
        onKO6_r, offreactionsS6_r, u_kappa, u_rho, [], [], [], minfluxflag);
end

%% Analyze results in KO simulation

% Calculate flux changes relative to baseline
flux_changes = zeros(length(onreactionsS6), 1);
for i = 1:length(onreactionsS6)
    % How different is this KO from baseline?
    flux_changes(i) = norm(flux6KO(:,i) - fluxr16a);  % Euclidean distance
end

% Find KOs with largest impact
[~, impact_order] = sort(flux_changes, 'descend');

fprintf('\nTop 10 impactful KOs (largest flux changes):\n');
for i = 1:10
    ko_idx = impact_order(i);
    fprintf('  %d. %s: flux change = %.2f, ATP change = %.2f\n', ...
        i, onreactionsS6{ko_idx}, flux_changes(ko_idx), ...
        growth6KO(ko_idx) - growthr16a);
end

% Find KOs that restore HI-like state based off eluclidean distane
flux_to_HI = zeros(length(onreactionsS6), 1);
for i = 1:length(onreactionsS6)
    flux_to_HI(i) = norm(flux6KO(:,i) - fluxr1hi);
end

[~, rescue_order] = sort(flux_to_HI, 'ascend');  % Closest to HI

fprintf('\nTop 25 genes that restore HI-like flux:\n');
for i = 1:25
    ko_idx = rescue_order(i);
    fprintf('  %d. %s (Index %d): distance to HI = %.2f\n', ...
        i, onreactionsS6{ko_idx}, ko_idx, flux_to_HI(ko_idx));
end

% KOs that restore HI-like state based off correlation
correlations = zeros(length(onreactionsS6), 1);
for i = 1:length(onreactionsS6)
    correlations(i) = corr(flux6KO(:,i), fluxr1hi, 'rows','complete');
end

[sorted_corr, sort_idx_corr] = sort(correlations, 'descend');

fprintf('\nTop 25 knock-outs by Pearson correlation:\n');
for j = 1:25
    i = sort_idx_corr(j);
    fprintf('%2d. %s (corr = %.3f)\n', j, onreactionsS6{i}, correlations(i));
end

% Cosine similarity 

cosine_sims = zeros(length(onreactionsS6), 1);
for i = 1:length(onreactionsS6)
    cosine_sims(i) = dot(flux6KO(:,i), fluxr1hi) / (norm(flux6KO(:,i)) * norm(fluxr1hi));
end

[sorted_cos, sort_idx_cos] = sort(cosine_sims, 'descend');

fprintf('\nTop 25 knock-outs by Cosine similarity:\n');
for j = 1:25
    i = sort_idx_cos(j);
    fprintf('%2d. %s (cosine = %.3f)\n', j, onreactionsS6{i}, cosine_sims(i));
end

S6_KO_table = table(onreactionsS6, flux_to_HI, correlations, ...
    'VariableNames', {'Gene', 'Euclidean_Distance', 'Correlation'});

writetable(S6_KO_table, 'S6_KO_analysis.csv');
%% Analyze KO effects on specific reactions

% Define reactions of interest
target_reactions = {
    'ATPS4m',        % ATP synthase (mitochondrial)
    'GAPD',          % Glycolysis
    'G6PDH2r',       % PPP
    'CSm',           % Citric acid cycle (citrate synthase)
    'SUCD1m',        % Succinate dehydrogenase
    'AKGDm',         % Alpha-ketoglutarate dehydrogenase
    'PDHm',          % Pyruvate dehydrogenase
    'HEX1',          % Hexokinase (glucose phosphorylation)
    'PYK',           % Pyruvate kinase
    'LDH_L'          % Lactate dehydrogenase
    'EX_o2_e'        % Oxygen uptake
    'EX_glc__D_e'    % Glucose uptake
};

% Get reaction indices
target_indices = zeros(length(target_reactions), 1);
for i = 1:length(target_reactions)
    idx = find(strcmp(model0.rxns, target_reactions{i}));
    if ~isempty(idx)
        target_indices(i) = idx(1);
    else
        fprintf('Warning: Reaction %s not found\n', target_reactions{i});
    end
end
target_indices(target_indices == 0) = [];  % Remove not found reactions

% Extract baseline fluxes for target reactions
flux_S6_targets = fluxr16a(target_indices);
flux_HI_targets = fluxr1hi(target_indices);

% Calculate distances for each KO
fprintf('\n=== Analyzing Reaction-Specific KO Effects ===\n');

% Pre-allocate results for each target reaction
reaction_distances = zeros(length(target_indices), length(onreactionsS6));
reaction_improvements = zeros(length(target_indices), length(onreactionsS6));

for rxn_idx = 1:length(target_indices)
    target_rxn_model_idx = target_indices(rxn_idx);
    
    fprintf('\nAnalyzing %s...\n', model0.rxns{target_rxn_model_idx});
    
    % Baseline distance for this reaction
    baseline_dist = abs(flux_S6_targets(rxn_idx) - flux_HI_targets(rxn_idx));
    
    for ko = 1:length(offreactionsS6)
        % Distance after this KO
        ko_flux = flux6KO(target_rxn_model_idx, ko);
        ko_dist = abs(ko_flux - flux_HI_targets(rxn_idx));
        
        % Store results
        reaction_distances(rxn_idx, ko) = ko_dist;
        reaction_improvements(rxn_idx, ko) = baseline_dist - ko_dist;  % Positive = improvement
    end
    
    % Find best KIs for this reaction
    [~, best_kos] = sort(reaction_distances(rxn_idx, :), 'ascend');
    
    fprintf('Top 5 KOs for %s:\n', model0.rxns{target_rxn_model_idx});
    for i = 1:min(5, length(best_kos))
        ko_idx = best_kos(i);
        improvement_pct = (reaction_improvements(rxn_idx, ko_idx) / baseline_dist) * 100;
        fprintf('  %d. %s: distance=%.4f, improvement=%.1f%%\n', ...
                i, onreactionsS6{ko_idx}, ...
                reaction_distances(rxn_idx, ko_idx), improvement_pct);
    end
end



