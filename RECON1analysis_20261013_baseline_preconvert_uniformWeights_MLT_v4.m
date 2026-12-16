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
zerogeneids = readtable('DEGs/zerogenes.csv'); %This is important, should be a list of zero expressed genes incorporating ALL YOUR DEG CONDITIONS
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
ddsgenesWY = readtable('DEGs/ddsgenes_hI_WY.csv');
ddsgenesidWY = ddsgenesWY(:,1);
ddsgenesmatWY = table2array(ddsgenesidWY);
diffgeneindWY = ismember(ddsgenesmatWY,recongeneids);
diffindWY = find(diffgeneindWY==1); 
RECONddsgenesWY = ddsgenesWY(diffindWY,:); 

% HI vs Vehicle
ddsgenesVY = readtable('DEGs/ddsgenes_hI_vehicle.csv');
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

%% ===== SIMILARITY METRICS =====
F = table2array(fluxtab_filtered);                 % rxns x conditions
names = fluxtab_filtered.Properties.VariableNames;
iHI = find(strcmp(names,'HI'));
stageIdx = setdiff(1:numel(names), iHI);
ref = F(:,iHI);
rxnNames = model0.rxns(active_reactions);
isEx = startsWith(rxnNames,'EX_');

slog = @(x) sign(x).*log1p(abs(x));

% Scaling: z-score each reaction across ALL conditions (stages + HI)
mu = mean(F,2);  sd = std(F,0,2);  okSd = sd > 1e-9;

% Each metric: function of (vector x, reference r), both full-length
M = struct();
M.Euclid_raw    = @(x,r) norm(x - r);
M.Euclid_slog   = @(x,r) norm(slog(x) - slog(r));            % PRIMARY (prespecify)
M.Euclid_z      = @(x,r) norm(((x-mu)./sd).*okSd - ((r-mu)./sd).*okSd);
M.Cosine_raw    = @(x,r) 1 - dot(x,r)/(norm(x)*norm(r));
M.Cosine_slog   = @(x,r) 1 - dot(slog(x),slog(r))/(norm(slog(x))*norm(slog(r)));
M.Pearson_slog  = @(x,r) corr(slog(x), slog(r));
M.Spearman      = @(x,r) corr(x, r, 'Type','Spearman');
M.Euclid_slog_noEx = @(x,r) norm(slog(x(~isEx)) - slog(r(~isEx)));

mNames = fieldnames(M);
D = nan(numel(stageIdx), numel(mNames));
for j = 1:numel(mNames)
    for k = 1:numel(stageIdx)
        D(k,j) = M.(mNames{j})(F(:,stageIdx(k)), ref);
    end
end
Dtab = array2table(D, 'VariableNames', mNames, 'RowNames', names(stageIdx));
disp(Dtab)

% Does the stage ordering agree across metrics?
fprintf('\nSpearman rho of (stage order vs distance), by metric:\n');
for j = 1:numel(mNames)
    [r,p] = corr((1:numel(stageIdx))', D(:,j), 'Type','Spearman');
    fprintf('  %-18s rho=%.2f  p=%.3f\n', mNames{j}, r, p);
end
fprintf('\nRank agreement between metrics (Spearman of distances):\n');
disp(array2table(corr(D,'Type','Spearman'), 'VariableNames', mNames, 'RowNames', mNames))


%% ===== CORRELATION METRICS (nonzero-restricted) =====
slog = @(x) sign(x).*log1p(abs(x));

nSt = numel(stageIdx);
rhoS = nan(nSt,1);  rhoK = nan(nSt,1);  rP = nan(nSt,1);  nUsed = nan(nSt,1);
for k = 1:nSt
    x = F(:,stageIdx(k));
    nz = (x ~= 0) | (ref ~= 0);
    nUsed(k) = sum(nz);
    rhoS(k) = corr(x(nz), ref(nz), 'Type','Spearman');            % primary
    rhoK(k) = corr(x(nz), ref(nz), 'Type','Kendall');             % tie-robust check
    rP(k)   = corr(slog(x(nz)), slog(ref(nz)));                   % secondary
end
disp(table(names(stageIdx)', rhoS, rhoK, rP, nUsed, ...
    'VariableNames',{'Stage','Spearman_rho','Kendall_tau','Pearson_slog','N_rxns'}))

% Fixed reaction set check: reactions nonzero in HI or in any stage
nzFixed = ref ~= 0 | any(F(:,stageIdx) ~= 0, 2);
rhoFixed = arrayfun(@(k) corr(F(nzFixed,stageIdx(k)), ref(nzFixed), 'Type','Spearman'), 1:nSt)';
disp(table(names(stageIdx)', rhoFixed, 'VariableNames',{'Stage','Spearman_fixedSet'}))

% Stability of the ranking (resampling reactions, not biological uncertainty)
rng(1); nB = 1000;  nzIdx = find(nzFixed);  rb = nan(nB,nSt);
for b = 1:nB
    ii = nzIdx(randi(numel(nzIdx), numel(nzIdx), 1));
    for k = 1:nSt
        rb(b,k) = corr(F(ii,stageIdx(k)), ref(ii), 'Type','Spearman');
    end
end
[~,bestB] = max(rb,[],2);
for k = 1:nSt
    fprintf('%s highest rho in %.0f%% of resamples\n', names{stageIdx(k)}, 100*mean(bestB==k));
end

%% ===== SIMILARITY METRICS FOR S6 ONLY=====
F = table2array(fluxtab6gb_filtered);                 % rxns x conditions
names = fluxtab6gb_filtered.Properties.VariableNames;
iHI = find(strcmp(names,'HI'));
stageIdx = setdiff(1:numel(names), iHI);
ref = F(:,iHI);
rxnNames = model0.rxns(active_reactions6gb);
isEx = startsWith(rxnNames,'EX_');

slog = @(x) sign(x).*log1p(abs(x));

% Scaling: z-score each reaction across ALL conditions (stages + HI)
mu = mean(F,2);  sd = std(F,0,2);  okSd = sd > 1e-9;

% Each metric: function of (vector x, reference r), both full-length
M = struct();
M.Euclid_raw    = @(x,r) norm(x - r);
M.Euclid_slog   = @(x,r) norm(slog(x) - slog(r));            % PRIMARY (prespecify)
M.Euclid_z      = @(x,r) norm(((x-mu)./sd).*okSd - ((r-mu)./sd).*okSd);
M.Cosine_raw    = @(x,r) 1 - dot(x,r)/(norm(x)*norm(r));
M.Cosine_slog   = @(x,r) 1 - dot(slog(x),slog(r))/(norm(slog(x))*norm(slog(r)));
M.Pearson_slog  = @(x,r) corr(slog(x), slog(r));
M.Spearman      = @(x,r) corr(x, r, 'Type','Spearman');
M.Euclid_slog_noEx = @(x,r) norm(slog(x(~isEx)) - slog(r(~isEx)));

mNames = fieldnames(M);
D = nan(numel(stageIdx), numel(mNames));
for j = 1:numel(mNames)
    for k = 1:numel(stageIdx)
        D(k,j) = M.(mNames{j})(F(:,stageIdx(k)), ref);
    end
end
Dtab = array2table(D, 'VariableNames', mNames, 'RowNames', names(stageIdx));
disp(Dtab)

%% ===== CORRELATION METRICS FOR S6 ONLY (nonzero-restricted) =====
slog = @(x) sign(x).*log1p(abs(x));

nSt = numel(stageIdx);
rhoS = nan(nSt,1);  rhoK = nan(nSt,1);  rP = nan(nSt,1);  nUsed = nan(nSt,1);
for k = 1:nSt
    x = F(:,stageIdx(k));
    nz = (x ~= 0) | (ref ~= 0);
    nUsed(k) = sum(nz);
    rhoS(k) = corr(x(nz), ref(nz), 'Type','Spearman');            % primary
    rhoK(k) = corr(x(nz), ref(nz), 'Type','Kendall');             % tie-robust check
    rP(k)   = corr(slog(x(nz)), slog(ref(nz)));                   % secondary
end
disp(table(names(stageIdx)', rhoS, rhoK, rP, nUsed, ...
    'VariableNames',{'Stage','Spearman_rho','Kendall_tau','Pearson_slog','N_rxns'}))

% Fixed reaction set check: reactions nonzero in HI or in any stage
nzFixed = ref ~= 0 | any(F(:,stageIdx) ~= 0, 2);
rhoFixed = arrayfun(@(k) corr(F(nzFixed,stageIdx(k)), ref(nzFixed), 'Type','Spearman'), 1:nSt)';
disp(table(names(stageIdx)', rhoFixed, 'VariableNames',{'Stage','Spearman_fixedSet'}))

% Stability of the ranking (resampling reactions, not biological uncertainty)
rng(1); nB = 1000;  nzIdx = find(nzFixed);  rb = nan(nB,nSt);
for b = 1:nB
    ii = nzIdx(randi(numel(nzIdx), numel(nzIdx), 1));
    for k = 1:nSt
        rb(b,k) = corr(F(ii,stageIdx(k)), ref(ii), 'Type','Spearman');
    end
end
[~,bestB] = max(rb,[],2);
for k = 1:nSt
    fprintf('%s highest rho in %.0f%% of resamples\n', names{stageIdx(k)}, 100*mean(bestB==k));
end

%% ===== NULL CONTROL: RANDOM GENE IDENTITY (UNMATCHED) =====
nIter = 100;  rng(2024);

% Sanity check
fchk = constrain_flux_regulation_inconsistencies_V2(model0, onreactionsS6_r, ...
    offreactionsS6_r, u_kappa, u_rho, [],[],[], minfluxflag);
fprintf('Max |flux diff| on rerun (S6): %g\n', max(abs(fchk - fluxr16a)));

% Gene pool
poolIDs = unique(recongeneids(~isnan(recongeneids)));
poolIDs = setdiff(poolIDs, zeroidsmat);
poolIDs = poolIDs(:);
fprintf('Gene pool size: %d\n', numel(poolIDs));

% Conditions (real reaction counts kept for the regression, not for matching)
conds(1).name = 'S0'; conds(1).tbl = RECONddsgenesS0; conds(1).flux = fluxr10;
conds(1).nOnReal = numel(onreactionsS0_r); conds(1).nOffReal = numel(offreactionsS0_r);
conds(2).name = 'S6'; conds(2).tbl = RECONddsgenes;   conds(2).flux = fluxr16a;
conds(2).nOnReal = numel(onreactionsS6_r); conds(2).nOffReal = numel(offreactionsS6_r);
nC = numel(conds);  nRxn = numel(fluxr1hi);
ref = fluxr1hi;

% ---- Run the null ----
nullFlux = nan(nRxn, nIter, nC);
nOn = nan(nIter, nC);  nOff = nan(nIter, nC);
failed = false(nIter, nC);

for c = 1:nC
    T0 = conds(c).tbl;
    for i = 1:nIter
        try
            T = T0;
            ids = poolIDs(randperm(numel(poolIDs), height(T0)));
            T.Var1 = ids(:);                            % random gene IDs, same log2FC
            [offG,kG] = process_downregulated_genes(T, recongeneids, model0, log2FC_t);
            [onG, rG] = process_upregulated_genes(T, recongeneids, model0, log2FC_t);
            [onR,~]  = mapGenesToReactions(model0, onG,  rG,      'min');
            [offR,~] = mapGenesToReactions(model0, offG, abs(kG), 'min');
            nullFlux(:,i,c) = constrain_flux_regulation_inconsistencies_V2(model0, ...
                onR, offR, u_kappa, u_rho, [],[],[], minfluxflag);
            nOn(i,c) = numel(onR);  nOff(i,c) = numel(offR);
        catch ME
            failed(i,c) = true;
            warning('Cond %s iter %d failed: %s', conds(c).name, i, ME.message);
        end
        if mod(i,10)==0
            fprintf('%s iter %d/%d  (%s)\n', conds(c).name, i, nIter, datestr(now,'HH:MM'));
            save('null_checkpoint.mat','nullFlux','nOn','nOff','failed','poolIDs');
        end
    end
end
save('null_unmatched_final.mat','nullFlux','nOn','nOff','failed','poolIDs');
fprintf('Failed solves: S0 %d, S6 %d\n', sum(failed(:,1)), sum(failed(:,2)));

% ---- Distance metrics (stored per metric, nothing overwritten) ----
isEx = startsWith(model0.rxns, 'EX_');
fprintf('Exchange rxns flagged: %d\n', sum(isEx));       % confirm the naming matches
metricNames = {'Euclid','Cosine','Euclid_noEx'};
metricFns = {
    @(x) norm(x - ref), ...
    @(x) 1 - dot(x,ref)/(norm(x)*norm(ref)), ...
    @(x) norm(x(~isEx) - ref(~isEx)) };

R = struct();
for m = 1:numel(metricNames)
    f = metricFns{m};
    dReal = nan(1,nC);  dNull = nan(nIter,nC);
    for c = 1:nC
        dReal(c) = f(conds(c).flux);
        for i = 1:nIter
            if ~failed(i,c) && ~any(isnan(nullFlux(:,i,c)))
                dNull(i,c) = f(nullFlux(:,i,c));
            end
        end
    end
    R.(metricNames{m}).dReal = dReal;
    R.(metricNames{m}).dNull = dNull;

    fprintf('\n--- %s ---\n', metricNames{m});
    for c = 1:nC
        dn = dNull(~isnan(dNull(:,c)), c);
        z = (dReal(c) - mean(dn)) / std(dn);
        p = (1 + sum(abs(dn - mean(dn)) >= abs(dReal(c) - mean(dn)))) / (1 + numel(dn));
        fprintf('%s: real=%.3g  null=%.3g+/-%.3g  z=%.2f  p=%.3f  real/null=%.2f  (n=%d)\n', ...
            conds(c).name, dReal(c), mean(dn), std(dn), z, p, dReal(c)/mean(dn), numel(dn));
    end
    ok = all(~isnan(dNull),2);
    dRealDelta = dReal(1) - dReal(2);
    dNullDelta = dNull(ok,1) - dNull(ok,2);
    pD = (1 + sum(abs(dNullDelta - mean(dNullDelta)) >= abs(dRealDelta - mean(dNullDelta)))) ...
         / (1 + numel(dNullDelta));
    fprintf('Delta (S0-S6): real=%.3g  null=%.3g+/-%.3g  p=%.3f  (n=%d)\n', ...
        dRealDelta, mean(dNullDelta), std(dNullDelta), pD, sum(ok));
end

% ---- Count check: are real counts inside the null's range? ----
nCon = nOn + nOff;
realCon = [conds(1).nOnReal + conds(1).nOffReal; conds(2).nOnReal + conds(2).nOffReal];
fprintf('\nReal ON/OFF  S0: %d/%d   S6: %d/%d\n', conds(1).nOnReal, conds(1).nOffReal, ...
    conds(2).nOnReal, conds(2).nOffReal);
fprintf('Null ON/OFF  S0: %.0f/%.0f   S6: %.0f/%.0f\n', mean(nOn(:,1),'omitnan'), ...
    mean(nOff(:,1),'omitnan'), mean(nOn(:,2),'omitnan'), mean(nOff(:,2),'omitnan'));
fprintf('Null total constraints  S0: %d-%d | S6: %d-%d\n', ...
    min(nCon(:,1)), max(nCon(:,1)), min(nCon(:,2)), max(nCon(:,2)));
fprintf('Real total constraints  S0: %d | S6: %d\n', realCon(1), realCon(2));

% ---- Diagnostics on raw Euclidean ----
dE = R.Euclid.dNull;  dReal_euc = R.Euclid.dReal;
figure; histogram(dE(:,1)); hold on; histogram(dE(:,2));
xline(dReal_euc(1),'b'); xline(dReal_euc(2),'r');
legend('null S0','null S6','real S0','real S6'); xlabel('Euclidean distance to HI');

[~,ord]  = sort((conds(1).flux - ref).^2, 'descend'); disp(model0.rxns(ord(1:10)))
[~,ord6] = sort((conds(2).flux - ref).^2, 'descend'); disp(model0.rxns(ord6(1:10)))

% ---- Regression on constraint count (now the main analysis) ----
ok = ~isnan(dE(:)) & ~isnan(nCon(:));
mdl = fitlm(nCon(ok), dE(ok));
[pred, ci] = predict(mdl, realCon, 'Prediction', 'observation');
disp(table(["S0";"S6"], dReal_euc(:), pred, ci(:,1), ci(:,2), ...
    'VariableNames', {'Cond','Real','Predicted','Lo95','Hi95'}))
fprintf('R^2 of distance ~ constraint count: %.3f\n', mdl.Rsquared.Ordinary);