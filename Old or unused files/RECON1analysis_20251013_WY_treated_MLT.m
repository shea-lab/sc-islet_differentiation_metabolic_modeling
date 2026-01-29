%% Metabolic modeling of Stage 6 vehicle and WY treated with log2FC paired rxns

% Last updated on 20251013 by Matt Tan (MLT)

%Purpose of this script is to perform gene regulated FBA on stage 6
%stem cell derived islets that were treated with or without WY.
%This is a modified version of Jess's script with corrections to
%gene/reaction handling and DEG table generation. Modified from the
%RECON1analysis_2024_03_07.m file. 

%In this script, we will perform FBA on Stage 6 SC-islets treated with
%either vehicle (veh) or WY (WY), and compare them both to human islets
%(unregulated FBA). Eventually, we will also compare to the simulated WY
%treatment once I figure out how to replicate it from Jess.

%You will need to generate .CSV files of differentially expressed genes
%using DESeq2, with entrez gene IDs in the first column. Will additionally
%need a list of zero expressed genes between all of your samples. There are
%R scripts that can do this.

%Use atp.c exchange reaction as the objective (same as Sriram's lab
%approach), use the exchange rxn bounds here that Jess used.

%% Initialization. Make sure everything you need is in one folder

cd('C:\Users\matt-\cobratoolbox') %change this to your COBRA install
initCobraToolbox %load COBRA

selpath = uigetdir('','Select the directory with all of your files'); %select directory containing your files
cd(selpath); %make that directory the current directory

%% Load in model and generate gene-rxn rules to convert genes to rxn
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
%    'lowerBound', 0, ...
%    'upperBound', 1000);
%modelATP = changeObjective(model, 'ATP_hydrolysis');

%fprintf('Objective set to: %s\n', modelATP.rxns{modelATP.c ~= 0});

%% Remove zero expressed genes

%Load file with gene ids of zero expessed genes
zerogeneids = readtable('zerogenes_2.csv'); %This is important, should be a list of zero expressed genes incorporating ALL YOUR DEG CONDITIONS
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

model0 = default_bounds_nickles(model0); %this is for testing nickle's bounds


%% Load differentially expressed genes from DESeq2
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
RECONddsgenesVeh = ddsgenesVY(diffindVY,:); 
% writetable(RECONddsgenesS5,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS5.csv')


%% Generate list of up and downregulated genes for each pairing
% Uses a helper function and associated each gene with it's Log2FC. Make
% sure to specify your log2FC threshold (last argument in the function)

log2FC_t = 0;

%S6WY vs HI
[offreactionsS6_WY, kappaS6_WY] = process_downregulated_genes(RECONddsgenesWY, recongeneids, model0, log2FC_t);
[onreactionsS6_WY, rhoS6_WY] = process_upregulated_genes(RECONddsgenesWY, recongeneids, model0, log2FC_t);

%S6Veh vs HI
[offreactionsS6_Veh, kappaS6_Veh] = process_downregulated_genes(RECONddsgenesVeh, recongeneids, model0, log2FC_t);
[onreactionsS6_Veh, rhoS6_Veh] = process_upregulated_genes(RECONddsgenesVeh, recongeneids, model0, log2FC_t);

%% Scaling for rho and kappa, do not use if not needed!!!
%From my testing, doesn't change too much, but it does make the S6 specific
%PCA look a lot better. Could be worth exploring scaling.
kappa_scale = 1E-3;

kappaS6_WY = kappaS6_WY*kappa_scale;
kappaS6_Veh = kappaS6_Veh*kappa_scale;

%% Convert gene names to reactions while keeping log2FC.

% Uses a helper script to pre convert genes to reactions, keeping the
% associated log2FC. If one reaction is affected by multiple genes, keep
% the lower log2FC value. Also, kappa needs to be positive values, not
% negative log2FC, so we use the absolute value here.

[onreactionsS6_WY_r, rhoS6_WY_r] = mapGenesToReactions(model0, onreactionsS6_WY, rhoS6_WY, 'mean');
[offreactionsS6_WY_r, kappaS6_WY_r] = mapGenesToReactions(model0, offreactionsS6_WY, abs(kappaS6_WY), 'mean');

[onreactionsS6_Veh_r, rhoS6_Veh_r] = mapGenesToReactions(model0, onreactionsS6_Veh, rhoS6_Veh, 'mean');
[offreactionsS6_Veh_r, kappaS6_Veh_r] = mapGenesToReactions(model0, offreactionsS6_Veh, abs(kappaS6_Veh), 'mean');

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

%S6 WY treated
[fluxr16WY, growthr16WY, objectiver16WY, inconsistenciesWY, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6_WY_r, offreactionsS6_WY_r, kappaS6_WY_r, rhoS6_WY_r, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better

%S6 Vehicle treated
[fluxr16Veh, growthr16Veh, objectiver16Veh, inconsistencies6Veh, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6_Veh_r, offreactionsS6_Veh_r, kappaS6_Veh_r, rhoS6_Veh_r, [],[],[], minfluxflag); 

%HI - just use a non regulated FBA, since everything else is relative to it
onblank = [];
offblank = [];
kappahi = 1E-3;
rhohi = 1;

[fluxr1hi, growthr1hi, objectiver1hi, inconsistenciesh, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onblank, offblank, kappahi, rhohi, [],[],[],minfluxflag);


%% Create table of all reactions with flux rates per stage
fluxtab = table(fluxr16WY, fluxr16Veh, fluxr1hi); %use this for all stages

fluxtab.Properties.VariableNames = ["WY","Vehicle","HI"];



%% PCA on flux values

% All stages comparison
fluxtab_2 = table2array(fluxtab);
[fluxcoeff, fluxscores] = pca(fluxtab_2);
comp1scores = fluxcoeff(:,1);
comp2scores = fluxcoeff(:,2); 

colors = [
    1 0 1         % WY - magenta
    0 1 1         % Vehicle - cyan
    0 0 0         % HI - black
    ];

figure(1)
hold on
labels = {'WY','Vehicle','HI'};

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

%% Compare specific rxns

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


