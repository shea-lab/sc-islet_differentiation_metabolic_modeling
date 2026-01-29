%% Simulation of WY treatment using non-uniform weights for WY

% This script will attempt to assign either a 10x increase or decrease to
% the reaction weights that are associated with concordant or discordant
% WY-affected genes in S6 vs HI. Currently does show what we are expecting

% Current version has PCA plot generation fixed, where we use the transpose
% of the rxn fluxes as is correct

%% Initialization. Make sure everything you need is in one folder

%cd('C:\Users\matt-\cobratoolbox') %don't actually need this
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



%% Remove zero expressed genes

HI6geneids = readtable('endgenes.csv');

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

%% SET EXCHANGE BOUNDS

model0 = default_bounds_nickles(model0); %this is for testing nickle's bounds

%% Load differentially expressed genes from DESeq2
% HI vs S6
ddsgenes = readtable('ddsgenes.csv');
ddsgenesid = ddsgenes(:,1);
ddsgenesmat = table2array(ddsgenesid);
diffgeneind = ismember(ddsgenesmat,recongeneids);
diffind = find(diffgeneind==1); %Find indices of dds table for differentially expressed genes in the model
RECONddsgenes = ddsgenes(diffind,:); %New table of DESeq output for genes in model
% writetable(RECONddsgenes,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenes.csv')


%% WY downstream genes
%DEseq results
ddsgenesWY = readtable('PPARexddsgenes.csv');
ddsgenesidWY = ddsgenesWY(:,1);
ddsgenesmatWY = table2array(ddsgenesidWY);
diffgeneindWY = ismember(ddsgenesmatWY,recongeneids);
diffindWY = find(diffgeneindWY==1); %Find indices of dds table for differentially expressed genes in the model
RECONddsgenesWY = ddsgenesWY(diffindWY,:); %New table of DESeq output for genes in model

%WY upregulated
upWY = readtable('PPARupgenes_2.csv');
upidWY = upWY(:,1);
upmatWY = table2array(upidWY);
upgeneindWY = ismember(upmatWY,recongeneids);
upindWY = find(upgeneindWY==1); %Find indices of dds table for differentially expressed genes in the model
RECONupWY = upWY(upindWY,:); %New table of DESeq output for genes in model
upFC = table2array(RECONupWY(:,2));
onupind = upFC>0;
offupind = upFC<0;
onupWY = RECONupWY(onupind, :);
offupWY = RECONupWY(offupind,:);

%WY downregulated
downWY = readtable('PPARdowngenes_2.csv');
downidWY = downWY(:,1);
downmatWY = table2array(downidWY);
downgeneindWY = ismember(downmatWY,recongeneids);
downindWY = find(downgeneindWY==1); %Find indices of dds table for differentially expressed genes in the model
RECONdownWY = downWY(downindWY,:); %New table of DESeq output for genes in model
downFC = table2array(RECONdownWY(:,2));
ondownind = downFC>0;
offdownind = downFC<0;
ondownWY = RECONdownWY(ondownind, :);
offdownWY = RECONdownWY(offdownind,:);


%% Generate list of upregulated and downregulated genes with associated log2FC

log2FC_t = 1;

%S6 vs HI
[offreactionsS6, kappaS6] = process_downregulated_genes(RECONddsgenes, recongeneids, model0, log2FC_t);
[onreactionsS6, rhoS6] = process_upregulated_genes(RECONddsgenes, recongeneids, model0, log2FC_t);


%% Convert the S6 genes to rxns
% We will handle the PPAR simulation conversion separately, they take
% special care

[onreactionsS6_r, rhoS6_r] = mapGenesToReactions(model0, onreactionsS6, rhoS6, 'mean');
[offreactionsS6_r, kappaS6_r] = mapGenesToReactions(model0, offreactionsS6, abs(kappaS6), 'mean');

%% Handle the PPAR simulation.
RECONddsgenesWY = sortrows(RECONddsgenesWY);
onupWY.Properties.VariableNames(2) = "log2FoldChange";
ondownWY.Properties.VariableNames(2) = "log2FoldChange";
offupWY.Properties.VariableNames(2) = "log2FoldChange";
offdownWY.Properties.VariableNames(2) = "log2FoldChange";




%% Process "ON" reactions (upregulated)
% This uses a different function to convert genes to reactions, since we
% want to make sure the simulated genes are modulating their respective
% reactions with a different rho and kappa.

CGON_scalar = 10; %Concordant genes that are on should be increased (PPAR predicts they should be upregulated)
DGON_scalar = 0.1; %Discordant genes that are on should be decreased (PPAR predicts they should be downregulated)
default_rho = 1.0; %Baseline rho value

% Step 1: Get gene IDs for each category and attach uniform rho's
baselineGenesOn = table2array(RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))>log2FC_t, 1));
concordantGenesOn = table2array(onupWY(:,1));    % PPAR-activated targets that went up, and are actually up
discordantGenesOn = table2array(ondownWY(:,1));  % PPAR-repressed that went up, but shouldn't be

weightsBaseline = default_rho*ones(length(baselineGenesOn), 1);
weightsConcordant = CGON_scalar*ones(length(concordantGenesOn), 1);
weightsDiscordant = DGON_scalar*ones(length(discordantGenesOn), 1);

% Step 2: Assemble the full gene list with associated uniform weights
genesListOn = [baselineGenesOn; concordantGenesOn; discordantGenesOn];
weightsListOn = [weightsBaseline; weightsConcordant; weightsDiscordant];
dummyMean = ones(length(genesListOn), 1);
fullListOn = [genesListOn, dummyMean, weightsListOn];
fullListOn = array2table(fullListOn);
fullListOn.Properties.VariableNames(1) = "Var1";
fullListOn.Properties.VariableNames(2) = "baseMean";
fullListOn.Properties.VariableNames(3) = "log2FoldChange";
[geneListOn_processed, rhoListOn_processed] = process_upregulated_genes(fullListOn, recongeneids, model0, 0); %Log2FC threshold is 0 because we already filter for 1 above

% Step 3: Convert gene list to reactions
[onreactionsS6WY, rhoS6WY] = mapGenesToReactions(model0, geneListOn_processed, rhoListOn_processed, 'mean');

% Step 4: Diagnostics
fprintf('Concordant genes (PPAR targets that went UP): %d genes\n', length(concordantGenesOn));
if ~isempty(concordantGenesOn)
    fprintf('  Gene IDs: %s\n', num2str(concordantGenesOn(1:min(10,end))'));
    if length(concordantGenesOn) > 10
        fprintf('  ... and %d more\n', length(concordantGenesOn)-10);
    end
end

fprintf('Discordant genes (PPAR-repressed that went UP): %d genes\n', length(discordantGenesOn));
if ~isempty(discordantGenesOn)
    fprintf('  Gene IDs: %s\n', num2str(discordantGenesOn(1:min(10,end))'));
    if length(discordantGenesOn) > 10
        fprintf('  ... and %d more\n', length(discordantGenesOn)-10);
    end
end

% Show some example concordant reactions
concordantRxns = onreactionsS6WY(rhoS6WY == default_rho*CGON_scalar);
if ~isempty(concordantRxns)
    fprintf('\nExample CONCORDANT ON reactions (weight=10):\n');
    for i = 1:min(5, length(concordantRxns))
        rxnIdx = find(strcmp(model0.rxns, concordantRxns{i}));
        if ~isempty(rxnIdx)
            fprintf('  %s: %s\n', concordantRxns{i}, model0.rxnNames{rxnIdx});
        end
    end
end

% Show some example discordant reactions
discordantRxns = onreactionsS6WY(rhoS6WY == default_rho*DGON_scalar);
if ~isempty(discordantRxns)
    fprintf('\nExample DISCORDANT ON reactions (weight=0.1):\n');
    for i = 1:min(5, length(discordantRxns))
        rxnIdx = find(strcmp(model0.rxns, discordantRxns{i}));
        if ~isempty(rxnIdx)
            fprintf('  %s: %s\n', discordantRxns{i}, model0.rxnNames{rxnIdx});
        end
    end
end
%% Process "OFF" reactions (downregulated)

CGOFF_scalar = -1E-2; %Concordant genes that are off should be increased (PPAR predicts that they should be downregulated, and they are)
DGOFF_scalar = -1E-4; %Discordant genes that are off should be decreased (PPAR predicts that they should be upregulated, but they're not)
default_kappa = -1E-3;

% Step 1: Get gene IDs for each category and attach uniform rho's
baselineGenesOff = table2array(RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))<-1*log2FC_t, 1));
concordantGenesOff = table2array(offdownWY(:,1));  % PPAR-repressed that went down in S6
discordantGenesOff = table2array(offupWY(:,1));    % PPAR-activated targets that went down in S6

weightsBaselineOff = default_kappa*ones(length(baselineGenesOff), 1);
weightsConcordantOff = CGOFF_scalar*ones(length(concordantGenesOff), 1);
weightsDiscordantOff = DGOFF_scalar*ones(length(discordantGenesOff), 1);

% Step 2: Assemble the full gene list with associated uniform weights
genesListOff = [baselineGenesOff; concordantGenesOff; discordantGenesOff];
weightsListOff = [weightsBaselineOff; weightsConcordantOff; weightsDiscordantOff];
dummyMeanOff = ones(length(genesListOff), 1);
fullListOff = [genesListOff, dummyMeanOff, weightsListOff];
fullListOff = array2table(fullListOff);
fullListOff.Properties.VariableNames(1) = "Var1";
fullListOff.Properties.VariableNames(2) = "baseMean";
fullListOff.Properties.VariableNames(3) = "log2FoldChange";
[geneListOff_processed, kappaListOff_processed] = process_downregulated_genes(fullListOff, recongeneids, model0, 0); %Log2FC threshold is 0 because we already filter for 1 above

% Step 3: Convert gene list to reactions
[offreactionsS6WY, kappaS6WY] = mapGenesToReactions(model0, geneListOff_processed, abs(kappaListOff_processed), 'mean');

fprintf('Concordant genes (weight=%.1fE-3 - PPAR-repressed that went DOWN): %d genes\n', CGOFF_scalar, length(concordantGenesOff));
if ~isempty(concordantGenesOff)
    fprintf('  Gene IDs: %s\n', num2str(concordantGenesOff(1:min(10,end))'));
    if length(concordantGenesOff) > 10
        fprintf('  ... and %d more\n', length(concordantGenesOff)-10);
    end
end

fprintf('Discordant genes (weight=%.1fE-3 - PPAR targets that went DOWN): %d genes\n', DGOFF_scalar, length(discordantGenesOff));
if ~isempty(discordantGenesOff)
    fprintf('  Gene IDs: %s\n', num2str(discordantGenesOff(1:min(10,end))'));
    if length(discordantGenesOff) > 10
        fprintf('  ... and %d more\n', length(discordantGenesOff)-10);
    end
end

% Show some example concordant reactions
concordantRxnsOff = offreactionsS6WY(kappaS6WY == CGOFF_scalar);
if ~isempty(concordantRxnsOff)
    fprintf('\nExample CONCORDANT OFF reactions (weight=%.3f, strongly enforce OFF):\n', CGOFF_scalar);
    for i = 1:min(5, length(concordantRxnsOff))
        rxnIdx = find(strcmp(model0.rxns, concordantRxnsOff{i}));
        if ~isempty(rxnIdx)
            fprintf('  %s: %s\n', concordantRxnsOff{i}, model0.rxnNames{rxnIdx});
        end
    end
end

% Show some example discordant reactions
discordantRxnsOff = offreactionsS6WY(kappaS6WY == DGOFF_scalar);
if ~isempty(discordantRxnsOff)
    fprintf('\nExample DISCORDANT OFF reactions (weight=%.3f, weakly enforce OFF):\n', DGOFF_scalar);
    for i = 1:min(5, length(discordantRxnsOff))
        rxnIdx = find(strcmp(model0.rxns, discordantRxnsOff{i}));
        if ~isempty(rxnIdx)
            fprintf('  %s: %s\n', discordantRxnsOff{i}, model0.rxnNames{rxnIdx});
        end
    end
end
%% Construct baseline ON and OFF reactions - no amplification or supression
geneListOn_baseline = [baselineGenesOn; concordantGenesOn; discordantGenesOn];
geneListOff_baseline = [baselineGenesOff; concordantGenesOff; discordantGenesOff];

dummyRho = ones(length(geneListOn_baseline), 1); %So because we're using uniform weighting, we don't actually need the true log2FCs, but we do need something there so the function still works
dummyMeanOn = ones(length(geneListOn_baseline), 1); %Same thing here, we don't need the mean, but our function needs to know that column 3 is log2FC
fullGeneListOn_baseline = [geneListOn_baseline, dummyMeanOn, dummyRho];
fullGeneListOn_baseline = array2table(fullGeneListOn_baseline);
fullGeneListOn_baseline.Properties.VariableNames(1) = "Var1";
fullGeneListOn_baseline.Properties.VariableNames(2) = "baseMean";
fullGeneListOn_baseline.Properties.VariableNames(3) = "log2FoldChange";

dummyKappa = -1E-3*ones(length(geneListOff_baseline), 1);
dummyMeanOff = ones(length(geneListOff_baseline), 1);
fullGeneListOff_baseline = [geneListOff_baseline, dummyMeanOff, dummyKappa];
fullGeneListOff_baseline = array2table(fullGeneListOff_baseline);
fullGeneListOff_baseline.Properties.VariableNames(1) = "Var1";
fullGeneListOff_baseline.Properties.VariableNames(2) = "baseMean";
fullGeneListOff_baseline.Properties.VariableNames(3) = "log2FoldChange";

% CONVERT GENES TO REACTIONS

[baselineGeneListOn_processed, baselineRhoListOn_processed] = process_upregulated_genes(fullGeneListOn_baseline, recongeneids, model0, 0); %We're using log2FC threshold of 0 here, since we already filtered for log2FC of 1 earlier in the script
[baselineGeneListOff_processed, baselineKappaListOff_processed] = process_downregulated_genes(fullGeneListOff_baseline, recongeneids, model0, 0);

[onreactionsS6WY_b, rhoS6WY_b] = mapGenesToReactions(model0, baselineGeneListOn_processed, baselineRhoListOn_processed, 'mean');
[offreactionsS6WY_b, kappaS6WY_b] = mapGenesToReactions(model0, baselineGeneListOff_processed, abs(baselineKappaListOff_processed), 'mean');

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

%onreactionsS6WY and offreactionsS6WY are already converted to reactions!.

minfluxflag = 1; %set this to 1 for parsiminous FBA
mode = 1; %Better to set this manually for each FBA.

%Change these to whatever uniform weight you want to use
u_rho = 1;
u_kappa = 0.001;

%S6 all 
[fluxr16a, growthr16a, objectiver16a, inconsistencies6, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6_r, offreactionsS6_r, u_kappa, u_rho, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better

%S6WY sim
[fluxr16WY, growthr16WY, objectiver16WY, inconsistencies6WY, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6WY, offreactionsS6WY, kappaS6WY, rhoS6WY, [],[],[], minfluxflag);

%S6WY sim baseline - no amplification or supression, just the PPAR genes
%added back into the model
[fluxr16WY_b, growthr16WY_b, objectiver16WY_b, inconsistencies6WY_b, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6WY_b, offreactionsS6WY_b, u_kappa, u_rho, [],[],[], minfluxflag);

%HI - just use a non regulated FBA, since everything else is relative to it
onblank = [];
offblank = [];
kappahi = 0.001;
rhohi = 1;

[fluxr1hi, growthr1hi, objectiver1hi, inconsistenciesh, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onblank, offblank, kappahi, rhohi, [],[],[],minfluxflag);


%% Create table of all reactions with flux rates per stage
fluxtab = table(fluxr16a, fluxr16WY, fluxr1hi); %use this for all stages

fluxtab_b = table(fluxr16WY_b, fluxr16WY, fluxr1hi);

fluxtab.Properties.VariableNames = ["S6","PPAR sim","HI"];

fluxtab_b.Properties.VariableNames = ["S6","PPAR sim","HI"];


%% WY_sim PCA on flux values

% All stages comparison
fluxtab_2 = table2array(fluxtab)';
[fluxcoeff, fluxscores] = pca(fluxtab_2);
comp1scores = fluxscores(:,1);
comp2scores = fluxscores(:,2); 

colors = [
    0 0 1         % S6 - blue
    1 0 1         % S6_WYsim - magenta
    0 0 0         % HI - black
    ];

figure(1)
hold on
labels = {'S6', 'S6 PPAR sim', 'HI'};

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

%% WY_sim PCA on flux values using WY baseline

% All stages comparison
fluxtab_b2 = table2array(fluxtab_b)';
[fluxcoeff, fluxscores] = pca(fluxtab_b2);
comp1scores = fluxscores(:,1);
comp2scores = fluxscores(:,2); 

colors = [
    0 0 1         % S6_WYsim baseline - blue
    1 0 1         % S6_WYsim - magenta
    0 0 0         % HI - black
    ];

figure(2)
hold on
labels = {'S6 baseline', 'S6 PPAR sim', 'HI'};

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
