initCobraToolbox %load COBRA
%% Initialization. Make sure everything you need is in one folder

cd('C:\Users\matt-\cobratoolbox') %change this to your COBRA install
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

% HI vs S5
ddsgenesS5 = readtable('ddsgenesS5.csv');
ddsgenesidS5 = ddsgenesS5(:,1);
ddsgenesmatS5 = table2array(ddsgenesidS5);
diffgeneindS5 = ismember(ddsgenesmatS5,recongeneids);
diffindS5 = find(diffgeneindS5==1); 
RECONddsgenesS5 = ddsgenesS5(diffindS5,:); 
%% 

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

%% WY downstream genes
%DEseq results
ddsgenesWY = readtable('PPARexddsgenes.csv');
ddsgenesidWY = ddsgenesWY(:,1);
ddsgenesmatWY = table2array(ddsgenesidWY);
diffgeneindWY = ismember(ddsgenesmatWY,recongeneids);
diffindWY = find(diffgeneindWY==1); %Find indices of dds table for differentially expressed genes in the model
RECONddsgenesWY = ddsgenesWY(diffindWY,:); %New table of DESeq output for genes in model

%WY upregulated
upWY = readtable('PPARupgenes.csv');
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
downWY = readtable('PPARdowngenes.csv');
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

%% TESTING SIMULATION METHOD
%Lets try generating the list of genes first, then converting to reactions
%all at the end, only if their new log2FC passes the threshold

%ON REACTIONS
CGON_scalar = 1.2; %Concordant genes that are on should be increased
DGON_scalar = 0.8; %Discordant genes that are on should be decreased

baselineGenesOn = table2array(RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))>log2FC_t, 1));
concordantGenesOn = table2array(onupWY(:,1));    % PPAR-activated targets that went up, and are actually up
discordantGenesOn = table2array(ondownWY(:,1));  % PPAR-repressed that went up, but shouldn't be

baselineGenesOn_rho = table2array(RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))>log2FC_t, 3));
concordantGenesOn_rho = table2array(onupWY(:,2))*CGON_scalar;    % PPAR targets that went up
discordantGenesOn_rho = table2array(ondownWY(:,2))*DGON_scalar;  % PPAR-repressed that went up

geneListOn = [baselineGenesOn; concordantGenesOn; discordantGenesOn];
rhoListOn = [baselineGenesOn_rho; concordantGenesOn_rho; discordantGenesOn_rho];
dummyMeanOn = ones(length(geneListOn), 1);
fullListOn = [geneListOn, dummyMeanOn, rhoListOn];
fullListOn = array2table(fullListOn);
fullListOn.Properties.VariableNames(1) = "Var1";
fullListOn.Properties.VariableNames(2) = "baseMean";
fullListOn.Properties.VariableNames(3) = "log2FoldChange";


[geneListOn_processed, rhoListOn_processed] = process_upregulated_genes(fullListOn, recongeneids, model0, log2FC_t);

%OFF REACTIONS
CGOFF_scalar = 1.2; %Concordant genes that are off should be increased
DGOFF_scalar = 0.8; %Discordant genes that are off should be decreased

baselineGenesOff = table2array(RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))<log2FC_t, 1));
concordantGenesOff = table2array(offdownWY(:,1));  % PPAR-repressed that went down
discordantGenesOff = table2array(offupWY(:,1));    % PPAR targets that went down

baselineGenesOff_kappa = table2array(RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))<log2FC_t, 3));
concordantGenesOff_kappa = table2array(offdownWY(:,2))*CGOFF_scalar;  % PPAR-repressed that went down
discordantGenesOff_kappa = table2array(offupWY(:,2))*DGOFF_scalar;    % PPAR targets that went down

geneListOff = [baselineGenesOff; concordantGenesOff; discordantGenesOff];
kappaListOff = [baselineGenesOff_kappa; concordantGenesOff_kappa; discordantGenesOff_kappa];
dummyMeanOff = ones(length(geneListOn), 1);
fullListOff = [geneListOff, dummyMeanOff, kappaListOff];
fullListOff = array2table(fullListOff);
fullListOff.Properties.VariableNames(1) = "Var1";
fullListOff.Properties.VariableNames(2) = "baseMean";
fullListOff.Properties.VariableNames(3) = "log2FoldChange";

% CONVERT GENES TO REACTIONS
[onreactionsS6WY, rhoS6WY] = mapGenesToReactions(model0, geneListOn, rhoListOn, 'min');
[offreactionsS6WY, kappaS6WY] = mapGenesToReactions(model0, offreactionsS6, abs(kappaS6), 'min');
%% Process "ON" reactions (upregulated)
% This uses a different function to convert genes to reactions, since we
% want to make sure the simulated genes are modulating their respective
% reactions with a different rho and kappa.

CGON_scalar = 1.2; %Concordant genes that are on should be increased
DGON_scalar = 0.8; %Discordant genes that are on should be decreased
default_rho = 1.0; %Baseline rho value

% Step 1: Get gene IDs for each category
baselineGenesOn = table2array(RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))>log2FC_t, 1));
concordantGenesOn = table2array(onupWY(:,1));    % PPAR targets that went up
discordantGenesOn = table2array(ondownWY(:,1));  % PPAR-repressed that went up

% Step 2: Map each gene category to reactions separately
[rxnsBaseline, weightsBaseline] = mapGenesToReactions2(model0, baselineGenesOn, default_rho);
[rxnsConcordant, weightsConcordant] = mapGenesToReactions2(model0, concordantGenesOn, default_rho*CGON_scalar);
[rxnsDiscordant, weightsDiscordant] = mapGenesToReactions2(model0, discordantGenesOn, default_rho*DGON_scalar);

% Step 3: Combine all reactions and weights
rxnListOn = [rxnsBaseline; rxnsConcordant; rxnsDiscordant];
weightListOn = [weightsBaseline; weightsConcordant; weightsDiscordant];

% Step 4: Handle reactions affected by multiple genes with different PPAR status
[onreactionsS6WY, ~, icOn] = unique(rxnListOn);
rhoS6WY = zeros(length(onreactionsS6WY), 1);

% Aggregation: prioritize concordant > baseline > discordant
for i = 1:length(onreactionsS6WY)
    rxnWeights = weightListOn(icOn == i);
    
    if any(rxnWeights == CGON_scalar)      % If any concordant PPAR gene
        rhoS6WY(i) = CGON_scalar;
    elseif any(rxnWeights == DGON_scalar)  % If any discordant PPAR gene
        rhoS6WY(i) = DGON_scalar;
    else                            % Only baseline genes
        rhoS6WY(i) = default_rho;
    end
end

fprintf('ON reactions: %d unique reactions from %d total gene mappings\n', ...
    length(onreactionsS6WY), length(rxnListOn));
fprintf('  Baseline weight: %d reactions\n', sum(rhoS6WY == default_rho));
fprintf('  Concordant weight: %d reactions\n', sum(rhoS6WY == default_rho*CGON_scalar));
fprintf('  Discordant weight: %d reactions\n', sum(rhoS6WY == default_rho*DGON_scalar));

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

CGOFF_scalar = 1.2; %Concordant genes that are off should be increased
DGOFF_scalar = 0.8; %Discordant genes that are off should be decreased
default_kappa = 1E-3;

% Step 1: Get gene IDs for each category
baselineGenesOff = table2array(RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))<log2FC_t, 1));
concordantGenesOff = table2array(offdownWY(:,1));  % PPAR-repressed that went down
discordantGenesOff = table2array(offupWY(:,1));    % PPAR targets that went down

% Step 2: Map each gene category to reactions separately
[rxnsBaselineOff, weightsBaselineOff] = mapGenesToReactions2(model0, baselineGenesOff, default_kappa);
[rxnsConcordantOff, weightsConcordantOff] = mapGenesToReactions2(model0, concordantGenesOff, default_kappa*CGOFF_scalar);
[rxnsDiscordantOff, weightsDiscordantOff] = mapGenesToReactions2(model0, discordantGenesOff, default_kappa*DGOFF_scalar);

% Step 3: Combine all reactions and weights
rxnListOff = [rxnsBaselineOff; rxnsConcordantOff; rxnsDiscordantOff];
weightListOff = [weightsBaselineOff; weightsConcordantOff; weightsDiscordantOff];

% Step 4: Handle reactions affected by multiple genes
[offreactionsS6WY, ~, icOff] = unique(rxnListOff);
kappaS6WY = zeros(length(offreactionsS6WY), 1);

% CORRECTED Aggregation: prioritize stronger enforcement (concordant > baseline > discordant)
for i = 1:length(offreactionsS6WY)
    rxnWeights = weightListOff(icOff == i);
    
    if any(rxnWeights == default_kappa*CGOFF_scalar)     % If any concordant PPAR gene (strongly enforce OFF)
        kappaS6WY(i) = default_kappa*CGOFF_scalar;
    elseif any(rxnWeights == default_kappa*DGOFF_scalar) % If any discordant PPAR gene (weakly enforce OFF)
        kappaS6WY(i) = default_kappa*DGOFF_scalar;
    else                              % Only baseline genes
        kappaS6WY(i) = default_kappa;
    end
end

fprintf('OFF reactions: %d unique reactions from %d total gene mappings\n', ...
    length(offreactionsS6WY), length(rxnListOff));
fprintf('  Baseline weight (1E-3): %d reactions\n', sum(kappaS6WY == default_kappa));
fprintf('  Concordant weight (%.1fE-3): %d reactions\n', CGOFF_scalar, sum(kappaS6WY == default_kappa*CGOFF_scalar));
fprintf('  Discordant weight (%.1fE-3): %d reactions\n', DGOFF_scalar, sum(kappaS6WY == default_kappa*DGOFF_scalar));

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
concordantRxnsOff = offreactionsS6WY(kappaS6WY == default_kappa*CGOFF_scalar);
if ~isempty(concordantRxnsOff)
    fprintf('\nExample CONCORDANT OFF reactions (weight=%.1fE-3, strongly enforce OFF):\n', CGOFF_scalar);
    for i = 1:min(5, length(concordantRxnsOff))
        rxnIdx = find(strcmp(model0.rxns, concordantRxnsOff{i}));
        if ~isempty(rxnIdx)
            fprintf('  %s: %s\n', concordantRxnsOff{i}, model0.rxnNames{rxnIdx});
        end
    end
end

% Show some example discordant reactions
discordantRxnsOff = offreactionsS6WY(kappaS6WY == default_kappa*DGOFF_scalar);
if ~isempty(discordantRxnsOff)
    fprintf('\nExample DISCORDANT OFF reactions (weight=%.1fE-3, weakly enforce OFF):\n', DGOFF_scalar);
    for i = 1:min(5, length(discordantRxnsOff))
        rxnIdx = find(strcmp(model0.rxns, discordantRxnsOff{i}));
        if ~isempty(rxnIdx)
            fprintf('  %s: %s\n', discordantRxnsOff{i}, model0.rxnNames{rxnIdx});
        end
    end
end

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


%HI - just use a non regulated FBA, since everything else is relative to it
onblank = [];
offblank = [];
kappahi = 0.001;
rhohi = 1;

[fluxr1hi, growthr1hi, objectiver1hi, inconsistenciesh, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onblank, offblank, kappahi, rhohi, [],[],[],minfluxflag);


%% Create table of all reactions with flux rates per stage
fluxtab = table(fluxr16a, fluxr16WY, fluxr1hi); %use this for all stages


fluxtab.Properties.VariableNames = ["S6","PPAR sim","HI"];



%% WY_sim PCA on flux values

% All stages comparison
fluxtab_2 = table2array(fluxtab);
[fluxcoeff, fluxscores] = pca(fluxtab_2);
comp1scores = fluxcoeff(:,1);
comp2scores = fluxcoeff(:,2); 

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


