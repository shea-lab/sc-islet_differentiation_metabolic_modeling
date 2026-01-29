%% Baseline metabolic modeling of Stage 0 - 6 with log2FC paired rxns

% Last updated on 20251013 by Matt Tan (MLT)

%Purpose of this script is to perform gene regulated FBA on all stages of
%stem cell derived islets to derive baselines metabolic pathways.
%This is a modified version of Jess's script with corrections to
%gene/reaction handling and DEG table generation. Modified from the
%RECON1analysis_2024_03_07.m file. This particular version is derived from
%RECON1analysis_20250929_baseline_MLT_v2.m

%The key difference in this script from my other baseline script is that
%this will preconvert the genes to reactions and keep the associated
%log2FC, which can then be used as rho and kappa on a per gene/rxn basis.
%However, we may have to implement scaling for the rho and kappa values

%This script also contains a section to do knock-in screening of
%downregulated genes is S6. Can easily adapt to other stages if necessary.

%You will need to generate .CSV files of differentially expressed genes
%using DESeq2, with entrez gene IDs in the first column. Will additionally
%need a list of zero expressed genes between all of your samples. There are
%R scripts that can do this.

%Use atp.c exchange reaction as the objective (same as Sriram's lab
%approach), use the exchange rxn bounds here that Jess used.

%% Initialization. Make sure everything you need is in one folder

cd('C:\Users\Matt-Desktop\cobratoolbox\') %change this to your COBRA install
initCobraToolbox %load COBRA

selpath = uigetdir('','Select the directory with all of your files'); %select directory containing your files
cd(selpath); %make that directory the current directory

%% Load model, and generate rules to enable gene-rxn conversion
load('RECON1.mat'); %load rconstruction
model = RECON1;

model = generateRules(model); %Need to convert the gene-rxn rules

%model = addBiomassRxn(model); %doesn't really change much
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
%this is what Jess had, I have no idea where they came from. Appear to be
%based on the media? Different stages use different medias, so may be worth
%digging deeper into this.

%Change the lowerbounds to a negative number to represent uptake from the
%media. Positive numbers here would indicate secretion. To completely open
%up (unrestrict) nutrient uptake, set lowerbound to something high (like
%negative 1000).

%model0 = fix_default_bounds(model0); %So RECON1 has bounds set to 999999, not good
%model0 = default_bounds_nickles_modified(model0); %this is for testing nickle's bounds with my modifications for media
model0 = default_bounds_nickles(model0); %this is for testing nickle's bounds
%model0 = set_exchange_bounds(model0); %these are our previous bounds


%% Load differentially expressed genes from DESeq2
% HI vs S6
ddsgenes = readtable('ddsgenes.csv');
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
% writetable(RECONddsgenesS0,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS0.csv')

% HI vs S1
ddsgenesS1 = readtable('ddsgenesS1.csv');
ddsgenesidS1 = ddsgenesS1(:,1);
ddsgenesmatS1 = table2array(ddsgenesidS1);
diffgeneindS1 = ismember(ddsgenesmatS1,recongeneids);
diffindS1 = find(diffgeneindS1==1); 
RECONddsgenesS1 = ddsgenesS1(diffindS1,:); 
% writetable(RECONddsgenesS1,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS1.csv')

% HI vs S2
ddsgenesS2 = readtable('ddsgenesS2.csv');
ddsgenesidS2 = ddsgenesS2(:,1);
ddsgenesmatS2 = table2array(ddsgenesidS2);
diffgeneindS2 = ismember(ddsgenesmatS2,recongeneids);
diffindS2 = find(diffgeneindS2==1); 
RECONddsgenesS2 = ddsgenesS2(diffindS2,:); 
% writetable(RECONddsgenesS2,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS2.csv')

% HI vs S3
ddsgenesS3 = readtable('ddsgenesS3.csv');
ddsgenesidS3 = ddsgenesS3(:,1);
ddsgenesmatS3 = table2array(ddsgenesidS3);
diffgeneindS3 = ismember(ddsgenesmatS3,recongeneids);
diffindS3 = find(diffgeneindS3==1); 
RECONddsgenesS3 = ddsgenesS3(diffindS3,:); 
% writetable(RECONddsgenesS3,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS3.csv')

% HI vs S4
ddsgenesS4 = readtable('ddsgenesS4.csv');
ddsgenesidS4 = ddsgenesS4(:,1);
ddsgenesmatS4 = table2array(ddsgenesidS4);
diffgeneindS4 = ismember(ddsgenesmatS4,recongeneids);
diffindS4 = find(diffgeneindS4==1); 
RECONddsgenesS4 = ddsgenesS4(diffindS4,:); 
% writetable(RECONddsgenesS4,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS4.csv')

% HI vs S5
ddsgenesS5 = readtable('ddsgenesS5.csv');
ddsgenesidS5 = ddsgenesS5(:,1);
ddsgenesmatS5 = table2array(ddsgenesidS5);
diffgeneindS5 = ismember(ddsgenesmatS5,recongeneids);
diffindS5 = find(diffgeneindS5==1); 
RECONddsgenesS5 = ddsgenesS5(diffindS5,:); 
% writetable(RECONddsgenesS5,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS5.csv')

% HI vs WY
ddsgenesWY = readtable('ddsgenes_hI_WY.csv');
ddsgenesidWY = ddsgenesWY(:,1);
ddsgenesmatWY = table2array(ddsgenesidWY);
diffgeneindWY = ismember(ddsgenesmatWY,recongeneids);
diffindWY = find(diffgeneindWY==1); 
RECONddsgenesWY = ddsgenesWY(diffindWY,:); 
% writetable(RECONddsgenesS5,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS5.csv')

% HI vs Vehicle
ddsgenesVY = readtable('ddsgenes_hI_vehicle.csv');
ddsgenesidVY = ddsgenesVY(:,1);
ddsgenesmatVY = table2array(ddsgenesidVY);
diffgeneindVY = ismember(ddsgenesmatVY,recongeneids);
diffindVY = find(diffgeneindVY==1); 
RECONddsgenesVY = ddsgenesVY(diffindVY,:); 
% writetable(RECONddsgenesS5,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS5.csv')


%% Generate list of up and downregulated genes for each pairing
% Uses a helper function and associated each gene with it's Log2FC. Make
% sure to specify your log2FC threshold (last argument in the function)

log2FC_t = 0; %By default we use log2FC threshold of 0, but can change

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

%% Scaling for rho and kappa, do not use if not needed!!!
%From my testing, need to scale kappa down to make sure downregulated genes
%do not overwhelm upregulated genes
kappa_scale = 1E-3;

kappaS6 = kappaS6*kappa_scale;
kappaS6g = kappaS6g*kappa_scale;
kappaS6b = kappaS6b*kappa_scale;
kappaS0 = kappaS0*kappa_scale;
kappaS1 = kappaS1*kappa_scale;
kappaS2 = kappaS2*kappa_scale;
kappaS3 = kappaS3*kappa_scale;
kappaS4 = kappaS4*kappa_scale;
kappaS5 = kappaS5*kappa_scale;

%% Convert gene names to reactions while keeping log2FC.

% Uses a helper script to pre convert genes to reactions, keeping the
% associated log2FC. If one reaction is affected by multiple genes, keep
% the lower log2FC value. Also, kappa needs to be positive values, not
% negative log2FC, so we use the absolute value here.

%set the aggregration method here (basically how to handle reactions being
%governed by multiple genes.Valid methods: min, max, mean, median
agg = 'mean'; 

[onreactionsS6_r, rhoS6_r] = mapGenesToReactions(model0, onreactionsS6, rhoS6, agg);
[offreactionsS6_r, kappaS6_r] = mapGenesToReactions(model0, offreactionsS6, abs(kappaS6), agg);

[onreactionsS6g_r, rhoS6g_r] = mapGenesToReactions(model0, onreactionsS6g, rhoS6g, agg);
[offreactionsS6g_r, kappaS6g_r] = mapGenesToReactions(model0, offreactionsS6g, abs(kappaS6g), agg);

[onreactionsS6b_r, rhoS6b_r] = mapGenesToReactions(model0, onreactionsS6b, rhoS6b, agg);
[offreactionsS6b_r, kappaS6b_r] = mapGenesToReactions(model0, offreactionsS6b, abs(kappaS6b), agg);

[onreactionsS0_r, rhoS0_r] = mapGenesToReactions(model0, onreactionsS0, rhoS0, agg);
[offreactionsS0_r, kappaS0_r] = mapGenesToReactions(model0, offreactionsS0, abs(kappaS0), agg);

[onreactionsS1_r, rhoS1_r] = mapGenesToReactions(model0, onreactionsS1, rhoS1, agg);
[offreactionsS1_r, kappaS1_r] = mapGenesToReactions(model0, offreactionsS1, abs(kappaS1), agg);

[onreactionsS2_r, rhoS2_r] = mapGenesToReactions(model0, onreactionsS2, rhoS2, agg);
[offreactionsS2_r, kappaS2_r] = mapGenesToReactions(model0, offreactionsS2, abs(kappaS2), agg);

[onreactionsS3_r, rhoS3_r] = mapGenesToReactions(model0, onreactionsS3, rhoS3, agg);
[offreactionsS3_r, kappaS3_r] = mapGenesToReactions(model0, offreactionsS3, abs(kappaS3), agg);

[onreactionsS4_r, rhoS4_r] = mapGenesToReactions(model0, onreactionsS4, rhoS4, agg);
[offreactionsS4_r, kappaS4_r] = mapGenesToReactions(model0, offreactionsS4, abs(kappaS4), agg);

[onreactionsS5_r, rhoS5_r] = mapGenesToReactions(model0, onreactionsS5, rhoS5, agg);
[offreactionsS5_r, kappaS5_r] = mapGenesToReactions(model0, offreactionsS5, abs(kappaS5), agg);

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

%For mode = 0, we have to use uniform rho and kappa (1 and 0.001
%respectively) for each gene due to reasons discussed above

minfluxflag = 1; %set this to 1 for parsiminous FBA
mode = 1; %Better to set this manually for each FBA. 

%S6 all 
[fluxr16a, growthr16a, objectiver16a, inconsistencies6, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6_r, offreactionsS6_r, kappaS6_r, rhoS6_r, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better

%S6 good 
[fluxr16g, growthr16g, objectiver16g, inconsistencies6g, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6g_r, offreactionsS6g_r, kappaS6g_r, rhoS6g_r, [],[],[], minfluxflag); 

%S6 bad 
[fluxr16b, growthr16b, objectiver16b, inconsistencies6b, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6b_r, offreactionsS6b_r, kappaS6b_r, rhoS6b_r, [],[],[], minfluxflag); 

%S0
[fluxr10, growthr10, objectiver10, inconsistencies0, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS0_r, offreactionsS0_r, kappaS0_r, rhoS0_r, [],[],[], minfluxflag);

%S1
[fluxr11, growthr11, objectiver11, inconsistencies1, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS1_r, offreactionsS1_r, kappaS1_r, rhoS1_r, [],[],[], minfluxflag);

%S2
[fluxr12, growthr12, objectiver12, inconsistencies2, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS2_r, offreactionsS2_r, kappaS2_r, rhoS2_r, [],[],[], minfluxflag);

%S3
[fluxr13, growthr13, objectiver13, inconsistencies3, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS3_r, offreactionsS3_r, kappaS3_r, rhoS3_r, [],[],[], minfluxflag);

%S4
[fluxr14, growthr14, objectiver14, inconsistencies4, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS4_r, offreactionsS4_r, kappaS4_r, rhoS4_r, [],[],[], minfluxflag);

%S5
[fluxr15, growthr15, objectiver15, inconsistencies5, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS5_r, offreactionsS5_r, kappaS5_r, rhoS5_r, [],[],[], minfluxflag);

%HI - just use a non regulated FBA, since everything else is relative to it
onblank = [];
offblank = [];
kappahi = 1E-3;
rhohi = 1;

[fluxr1hi, growthr1hi, objectiver1hi, inconsistenciesh, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onblank, offblank, kappahi, rhohi, [],[],[],minfluxflag);

%In addition to PCA below, can run my script "FLux_comparisons_stages.m" to
%get sub system level analysis. However

%% Create table of all reactions with flux rates per stage
fluxtab = table(fluxr10, fluxr11, fluxr12, fluxr13,fluxr14, fluxr15,...
    fluxr16a, fluxr1hi); %use this for all stages

%fluxtab = table(fluxr14, fluxr15, fluxr16a, fluxr1hi); % Use this for just the late stages

fluxtab6 = table(fluxr16a,fluxr16g, fluxr16b, fluxr1hi); %this is for good vs bad comparisons

fluxtab.Properties.VariableNames = ["S0","S1","S2","S3","S4","S5","S6","HI"];
fluxtab6.Properties.VariableNames = ["S6","S6 good","S6 bad","HI"];


%% PCA on flux values

% All stages comparison
fluxtab_2 = table2array(fluxtab);
[fluxcoeff, fluxscores, ~, ~, explained] = pca(fluxtab_2);
comp1scores = fluxcoeff(:,1);
comp2scores = fluxcoeff(:,2); 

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

title('PCA')
xlabel('PC1')
ylabel('PC2')
hold off

%Just human and 6 all, good and bad
fluxtab6_2 = table2array(fluxtab6);
[fluxcoeff6, fluxscores6, ~, ~, explained6] = pca(fluxtab6_2);
comp1scores6 = fluxcoeff6(:,1);
comp2scores6 = fluxcoeff6(:,2);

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
title('PCA')
xlabel('PC1')
ylabel('PC2')
hold off

%% GLP1R perturbations for S6 (Exendin4 treatment target)
onreactionsS6GLPon = onreactionsS6;
rhoS6GLPon = rhoS6;

%% Corrected version of knock in screen
fprintf('Running knock-in screen for %d OFF reactions...\n', length(offreactionsS6));

% Pre-allocate results (OUTSIDE loop)
flux6KI = zeros(length(model0.rxns), length(offreactionsS6));
growth6KI = zeros(length(offreactionsS6), 1);
objective6KI = zeros(length(offreactionsS6), 1);

% Run KI for each OFF reaction. Use parallel computing if possible
for i = 1:length(offreactionsS6) %change to 'for' if necessary
    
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
        onreactionsS6_r, offKI6_r, kappaKI6_r, rhoS6_r, [], [], [], minfluxflag);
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
    rhoKO6(i) = [];  % ← FIX: Also remove from kappa
    
    % Convert the offreaction genes to actual reactions
    [onKO6_r, rhoKO6_r] = mapGenesToReactions(model0, onKO6, rhoKO6, 'min');

    % Run with modified constraints
    [flux6KO(:,i), growth6KO(i), objective6KO(i),inconsistencies6KO, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,...
        onKO6_r, offreactionsS6_r, kappaS6_r, rhoKO6_r, [], [], [], minfluxflag);
end

%% Analyze results in KO simulation

% Calculate flux changes relative to baseline
flux_changes = zeros(length(onreactionsS6), 1);
for i = 1:length(onreactionsS6)
    % How different is this KI from baseline?
    flux_changes(i) = norm(flux6KO(:,i) - fluxr16a);  % Euclidean distance
end

% Find KIs with largest impact
[~, impact_order] = sort(flux_changes, 'descend');

fprintf('\nTop 10 impactful KIs (largest flux changes):\n');
for i = 1:10
    ki_idx = impact_order(i);
    fprintf('  %d. %s: flux change = %.2f, ATP change = %.2f\n', ...
        i, onreactionsS6{ki_idx}, flux_changes(ki_idx), ...
        growth6KO(ki_idx) - growthr16a);
end

% Find KIs that restore HI-like state based off eluclidean distane
flux_to_HI = zeros(length(onreactionsS6), 1);
for i = 1:length(onreactionsS6)
    flux_to_HI(i) = norm(flux6KO(:,i) - fluxr1hi);
end

[~, rescue_order] = sort(flux_to_HI, 'ascend');  % Closest to HI

fprintf('\nTop 25 reactions that restore HI-like flux:\n');
for i = 1:25
    ki_idx = rescue_order(i);
    fprintf('  %d. %s (Index %d): distance to HI = %.2f\n', ...
        i, onreactionsS6{ki_idx}, ki_idx, flux_to_HI(ki_idx));
end

% KIs that restore HI-like state based off correlation
correlations = zeros(length(onreactionsS6), 1);
for i = 1:length(onreactionsS6)
    correlations(i) = corr(flux6KO(:,i), fluxr1hi, 'rows','complete');
end

[sorted_corr, sort_idx_corr] = sort(correlations, 'descend');

fprintf('\nTop 25 knock-ins by Pearson correlation:\n');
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

fprintf('\nTop 25 knock-ins by Cosine similarity:\n');
for j = 1:25
    i = sort_idx_cos(j);
    fprintf('%2d. %s (cosine = %.3f)\n', j, onreactionsS6{i}, cosine_sims(i));
end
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
    
    for ko = 1:length(offreactionsS6)
        % Distance after this KI
        ko_flux = flux6KO(target_rxn_model_idx, ko);
        ko_dist = abs(ko_flux - flux_HI_targets(rxn_idx));
        
        % Store results
        reaction_distances(rxn_idx, ko) = ko_dist;
        reaction_improvements(rxn_idx, ko) = baseline_dist - ko_dist;  % Positive = improvement
    end
    
    % Find best KIs for this reaction
    [~, best_kis] = sort(reaction_distances(rxn_idx, :), 'ascend');
    
    fprintf('Top 5 KOs for %s:\n', model0.rxns{target_rxn_model_idx});
    for i = 1:min(5, length(best_kos))
        ko_idx = best_kos(i);
        improvement_pct = (reaction_improvements(rxn_idx, ko_idx) / baseline_dist) * 100;
        fprintf('  %d. %s: distance=%.4f, improvement=%.1f%%\n', ...
                i, offreactionsS6{ko_idx}, ...
                reaction_distances(rxn_idx, ko_idx), improvement_pct);
    end
end


%% PCA on KO screen
[fluxcoeffKO, fluxscoresKO] = pca(flux6KO);
comp1KO = fluxcoeffKO(:,1);
comp2KO = fluxcoeffKO(:,2); 

figure(3)
hold on
for i= 1:length(comp1KO)
    scatter(comp1KO(i),comp2KO(i),'filled')
end
title('PCA')
xlabel('PC1')
ylabel('PC2')

%% PCA on KI screen w/ HI and S6
flux6KItab = [fluxtab6 flux6KI];

[fluxcoeffKI6HI, fluxscoresKI6HI] = pca(flux6KItab);
comp1KI6HI = fluxcoeffKI6HI(:,1);
comp2KI6HI = fluxcoeffKI6HI(:,2); 

%% PCA on KI screen w/ HI and S6 5x
flux6KItab5 = [fluxtab6 flux6KI5];

[fluxcoeffKI6HI5, fluxscoresKI6HI5] = pca(flux6KItab5);
comp1KI6HI5 = fluxcoeffKI6HI5(:,1);
comp2KI6HI5 = fluxcoeffKI6HI5(:,2); 

%Plot
figure(8)
hold on
for i= 1:length(comp1KI6HI5)
    scatter(comp1KI6HI5(i),comp2KI6HI5(i),'filled')
    legend('S6','HI',offreactionsS6(1:i-2))
end

title('PCA')
xlabel('PC1')
ylabel('PC2')
%% PCA on KO screen w/ HI and S6
flux6KOtab = [fluxtab6 flux6KO];

[fluxcoeffKO6HI, fluxscoresKO6HI] = pca(flux6KOtab);
comp1KO6HI = fluxcoeffKO6HI(:,1);
comp2KO6HI = fluxcoeffKO6HI(:,2); 
%% PCA plot of KO

figure(4)
hold on
for i= 1:length(comp1KO6HI)
    scatter(comp1KO6HI(i),comp2KO6HI(i),'filled')
    legend('S6','HI',allgenes(1:i-2))
end

title('PCA')
xlabel('PC1')
ylabel('PC2')

figure (5) %Condensed to show first KO since all overlap
hold on
scatter(comp1KO6HI(1),comp2KO6HI(1),'filled')
scatter(comp1KO6HI(2),comp2KO6HI(2),'filled')
scatter(comp1KO6HI(3),comp2KO6HI(3),'filled')
legend('S6','HI','KO')
title('PCA')
xlabel('PC1')
ylabel('PC2')

%% PCA plot of KI

figure(6)
hold on
for i= 1:length(comp1KI6HI)
    scatter(comp1KI6HI(i),comp2KI6HI(i),'filled')
    legend('S6','HI',offreactionsS6(1:i-2))
end

title('PCA')
xlabel('PC1')
ylabel('PC2')

%% 

figure (7) %Condensed to show first KI since all overlap
hold on
scatter(comp1KI6HI(1),comp2KI6HI(1),'filled')
scatter(comp1KI6HI(2),comp2KI6HI(2),'filled')
scatter(comp1KI6HI(3),comp2KI6HI(3),'filled')
legend('S6','HI','KI')
title('PCA')
xlabel('PC1')
ylabel('PC2')

%% Heatmap of KO
clims = [-1 1];
imagesc(flux6KOtab(:,:),clims)
colorbar

clims = [-1 1];
imagesc(flux6KItab(:,:),clims)
colorbar

%% Calculate flux differences

% fluxdiff = fluxr1hi - fluxr16;
% fluxdifftab = table(model0.rxnNames, fluxdiff);

fluxdiff6 = fluxr1hi - fluxr16a;
fluxdifftab6 = table(model0.rxnNames, fluxdiff6);

fluxdiff0 = fluxr1hi - fluxr10;
fluxdifftab0 = table(model0.rxnNames, fluxdiff0);

fluxdiff1 = fluxr1hi - fluxr11;
fluxdifftab1 = table(model0.rxnNames, fluxdiff1);

fluxdiff2 = fluxr1hi - fluxr12;
fluxdifftab2 = table(model0.rxnNames, fluxdiff2);

fluxdiff3 = fluxr1hi - fluxr13;
fluxdifftab3 = table(model0.rxnNames, fluxdiff3);

fluxdiff4 = fluxr1hi - fluxr14;
fluxdifftab4 = table(model0.rxnNames, fluxdiff4);

fluxdiff5 = fluxr1hi - fluxr15;
fluxdifftab5 = table(model0.rxnNames, fluxdiff5);
%% Graphs
%S6 5x
% clims = [-1 1];
% imagesc(fluxdiff,clims)
% colorbar
% 
% fluxind = find(fluxdiff~=0);
% fluxrxns = fluxdifftab(fluxind,:);
% fluxind_5 = find(abs(fluxdiff)>0.5);
% fluxrxns_5 = fluxdifftab(fluxind_5,:);
% fluxind_1 = find(abs(fluxdiff)>0.01);
% fluxrxns_1 = fluxdifftab(fluxind_1,:);

% clims = [-1 1];
% imagesc(table2array(fluxrxns(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns_5(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns_1(:,2)),clims)
% colorbar

%S6
fluxind6 = find(fluxdiff6~=0);
fluxrxns6 = fluxdifftab6(fluxind6,:);
fluxind6_5 = find(abs(fluxdiff6)>0.5);
fluxrxns6_5 = fluxdifftab6(fluxind6_5,:);
fluxind6_1 = find(abs(fluxdiff6)>0.01);
fluxrxns6_1 = fluxdifftab6(fluxind6_1,:);

 clims = [-1 1];
 imagesc(table2array(fluxrxns6(:,2)),clims)
 colorbar
imagesc(table2array(fluxrxns6_5(:,2)),clims)
colorbar
imagesc(table2array(fluxrxns6_1(:,2)),clims)
colorbar

%S0
fluxind0 = find(fluxdiff0~=0);
fluxrxns0 = fluxdifftab0(fluxind0,:);
fluxind0_5 = find(abs(fluxdiff0)>0.5);
fluxrxns0_5 = fluxdifftab0(fluxind0_5,:);
fluxind0_1 = find(abs(fluxdiff0)>0.01);
fluxrxns0_1 = fluxdifftab0(fluxind0_1,:);

% clims = [-1 1];
% imagesc(table2array(fluxrxns0(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns0_5(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns0_1(:,2)),clims)
% colorbar

%S1
fluxind1 = find(fluxdiff1~=0);
fluxrxns1 = fluxdifftab1(fluxind1,:);
fluxind1_5 = find(abs(fluxdiff1)>0.5);
fluxrxns1_5 = fluxdifftab1(fluxind1_5,:);
fluxind1_1 = find(abs(fluxdiff1)>0.01);
fluxrxns1_1 = fluxdifftab1(fluxind1_1,:);

% clims = [-1 1];
% imagesc(table2array(fluxrxns1(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns1_5(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns1_1(:,2)),clims)
% colorbar

%S2
fluxind2 = find(fluxdiff2~=0);
fluxrxns2 = fluxdifftab2(fluxind2,:);
fluxind2_5 = find(abs(fluxdiff2)>0.5);
fluxrxns2_5 = fluxdifftab2(fluxind2_5,:);
fluxind2_1 = find(abs(fluxdiff2)>0.01);
fluxrxns2_1 = fluxdifftab2(fluxind2_1,:);

% clims = [-1 1];
% imagesc(table2array(fluxrxns2(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns2_5(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns2_1(:,2)),clims)
% colorbar

%S3
fluxind3 = find(fluxdiff3~=0);
fluxrxns3 = fluxdifftab3(fluxind3,:);
fluxind3_5 = find(abs(fluxdiff3)>0.5);
fluxrxns3_5 = fluxdifftab3(fluxind3_5,:);
fluxind3_1 = find(abs(fluxdiff3)>0.01);
fluxrxns3_1 = fluxdifftab3(fluxind3_1,:);

% clims = [-1 1];
% imagesc(table2array(fluxrxns3(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns3_5(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns3_1(:,2)),clims)
% colorbar

%S4
% clims = [-1 1];
% imagesc(fluxdiff4,clims)
% colorbar

fluxind4 = find(fluxdiff4~=0);
fluxrxns4 = fluxdifftab4(fluxind4,:);
fluxind4_5 = find(abs(fluxdiff4)>0.5);
fluxrxns4_5 = fluxdifftab4(fluxind4_5,:);
fluxind4_1 = find(abs(fluxdiff4)>0.01);
fluxrxns4_1 = fluxdifftab4(fluxind4_1,:);

% clims = [-1 1];
% imagesc(table2array(fluxrxns4(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns4_5(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns4_1(:,2)),clims)
% colorbar

%S5
% clims = [-1 1];
% imagesc(fluxdiff5,clims)
% colorbar

fluxind5 = find(fluxdiff5~=0);
fluxrxns5 = fluxdifftab5(fluxind5,:);
fluxind5_5 = find(abs(fluxdiff5)>0.5);
fluxrxns5_5 = fluxdifftab5(fluxind5_5,:);
fluxind5_1 = find(abs(fluxdiff5)>0.01);
fluxrxns5_1 = fluxdifftab5(fluxind5_1,:);

% clims = [-1 1];
% imagesc(table2array(fluxrxns5(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns5_5(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns5_1(:,2)),clims)
% colorbar

%rxn tables
%rxntab1 = [fluxrxns0_1, fluxrxns1_1, fluxrxns2_1, fluxrxns3_1, fluxrxns4_1,...
    % fluxrxns5_1, fluxrxns6_1];

% %Set offreactions to deleted
% [model6totoff, hasEffect6totoff, constrRxnNames6totoff, deletedGenes6totoff]...
%     = deleteModelGenes(model0, offreactions);
% 
% %Optimal solutions via COBRA
% optsoln0 = enumerateOptimalSolutions(model0); 
% soln = optimizeCbModel(model0);
% optsoln6 = enumerateOptimalSolutions(model6totoff);
% soln6 = optimizeCbModel(model6totoff);


Flux_rxn_list = table(model0.rxnNames, fluxr16a, 'VariableNames', {'Reaction', 'Flux_S6'});


