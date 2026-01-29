%% This is not done yet, use the uniform weights one for now

initCobraToolbox %load COBRA
%% 

selpath = uigetdir; %select directory containing your files
cd(selpath); %make that directory the current directory
load('RECON1.mat'); %load rconstruction
model = RECON1;
model = generateRules(model); %Need to convert the gene-rxn rules
%% CHANGE OBJECTIVE
%Set ATP production as objective function
modelATP = addExchangeRxn(model,{'atp_c'},0,100); 
   modelATP.c(find(modelATP.c)) = 0; % sets any other objective to 0
   modelATP.c(end) = 1;
fprintf('Objective set to: %s\n', modelATP.rxns{modelATP.c ~= 0});

%% SET EXCHANGE BOUNDS

model0 = default_bounds_nickles(model0); %this is for testing nickle's bounds

%% Remove zero expressed genes
%Load file with gene expression data for S6 and HI
%modelATP=modelCa;
HI6geneids = readtable('endgenes.csv');


%Load file with gene ids of zero expessed genes
zerogeneids = readtable('zerogenes.csv');
zeroidsmat = table2array(zerogeneids);
zeroidsmat(isnan(zeroidsmat)) = [];
recongeneids = regexprep(RECON1.genes, '_\S*$', ''); %Remove compartment notation for matching
recongeneids = str2double(recongeneids);
zeroidind = ismember(recongeneids,zeroidsmat); 
zeroinds = find(zeroidind ==1); %Find indices for 0 genes
RECON0genes = RECON1.genes(zeroinds); %Generate list of 0 expressed genes
% [model0, hasEffect0, constrRxnNames0, deletedGenes0] = deleteModelGenes(RECON1, RECON0genes);

% [model0, hasEffect0, constrRxnNames0, deletedGenes0] = deleteModelGenes(multimod, RECON0genes);
 [model0, hasEffect0, constrRxnNames0, deletedGenes0] = deleteModelGenes(modelATP, RECON0genes);
% [model0, hasEffect0, constrRxnNames0, deletedGenes0] = deleteModelGenes(modelCa, RECON0genes);

fprintf('Deleted %d genes\n', length(deletedGenes0));
fprintf('Affected %d reactions\n', sum(hasEffect0));

% Rebuild gene ID list from the modified model
recongeneids = regexprep(model0.genes, '_\S*$', '');
recongeneids = str2double(recongeneids);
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

%S6 vs HI
[offreactionsS6, kappaS6] = process_downregulated_genes(RECONddsgenes, recongeneids, model0, 0);
[onreactionsS6, rhoS6] = process_upregulated_genes(RECONddsgenes, recongeneids, model0, 0);

%S6 good vs HI
[offreactionsS6g, kappaS6g] = process_downregulated_genes(RECONddsgenes6g, recongeneids, model0, 0);
[onreactionsS6g, rhoS6g] = process_upregulated_genes(RECONddsgenes6g, recongeneids, model0, 0);

%S6 bad vs HI
[offreactionsS6b, kappaS6b] = process_downregulated_genes(RECONddsgenes6b, recongeneids, model0, 0);
[onreactionsS6b, rhoS6b] = process_upregulated_genes(RECONddsgenes6b, recongeneids, model0, 0);

%S5 vs  HI
[offreactionsS5, kappaS5] = process_downregulated_genes(RECONddsgenesS5, recongeneids, model0, 0);
[onreactionsS5, rhoS5] = process_upregulated_genes(RECONddsgenesS5, recongeneids, model0, 0);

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

% Step 1: Get gene IDs for each category
baselineGenesOn = table2array(RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))>0, 1));
concordantGenesOn = table2array(onupWY(:,1));    % PPAR targets that went up
discordantGenesOn = table2array(ondownWY(:,1));  % PPAR-repressed that went up

% Step 2: Map each gene category to reactions separately
[rxnsBaseline, weightsBaseline] = mapGenesToReactions2(model0, baselineGenesOn, 1.0);
[rxnsConcordant, weightsConcordant] = mapGenesToReactions2(model0, concordantGenesOn, 1.2);
[rxnsDiscordant, weightsDiscordant] = mapGenesToReactions2(model0, discordantGenesOn, 0.8);

% Step 3: Combine all reactions and weights
rxnListOn = [rxnsBaseline; rxnsConcordant; rxnsDiscordant];
weightListOn = [weightsBaseline; weightsConcordant; weightsDiscordant];

% Step 4: Handle reactions affected by multiple genes with different PPAR status
[onreactionsS6WY, ~, icOn] = unique(rxnListOn);
rhoS6WY = zeros(length(onreactionsS6WY), 1);

% Aggregation: prioritize concordant > baseline > discordant
for i = 1:length(onreactionsS6WY)
    rxnWeights = weightListOn(icOn == i);
    
    if any(rxnWeights == 1.2)      % If any concordant PPAR gene
        rhoS6WY(i) = 1.2;
    elseif any(rxnWeights == 0.8)  % If any discordant PPAR gene
        rhoS6WY(i) = 0.8;
    else                            % Only baseline genes
        rhoS6WY(i) = 1.0;
    end
end

fprintf('ON reactions: %d unique reactions from %d total gene mappings\n', ...
    length(onreactionsS6WY), length(rxnListOn));
fprintf('  Baseline weight (1.0): %d reactions\n', sum(rhoS6WY == 1.0));
fprintf('  Concordant weight (1.2): %d reactions\n', sum(rhoS6WY == 1.2));
fprintf('  Discordant weight (0.8): %d reactions\n', sum(rhoS6WY == 0.8));

fprintf('Concordant genes (weight=1.2 - PPAR targets that went UP): %d genes\n', length(concordantGenesOn));
if ~isempty(concordantGenesOn)
    fprintf('  Gene IDs: %s\n', num2str(concordantGenesOn(1:min(10,end))'));
    if length(concordantGenesOn) > 10
        fprintf('  ... and %d more\n', length(concordantGenesOn)-10);
    end
end

fprintf('Discordant genes (weight=0.8 - PPAR-repressed that went UP): %d genes\n', length(discordantGenesOn));
if ~isempty(discordantGenesOn)
    fprintf('  Gene IDs: %s\n', num2str(discordantGenesOn(1:min(10,end))'));
    if length(discordantGenesOn) > 10
        fprintf('  ... and %d more\n', length(discordantGenesOn)-10);
    end
end

% Show some example concordant reactions
concordantRxns = onreactionsS6WY(rhoS6WY == 1.2);
if ~isempty(concordantRxns)
    fprintf('\nExample CONCORDANT ON reactions (weight=1.2):\n');
    for i = 1:min(5, length(concordantRxns))
        rxnIdx = find(strcmp(model0.rxns, concordantRxns{i}));
        if ~isempty(rxnIdx)
            fprintf('  %s: %s\n', concordantRxns{i}, model0.rxnNames{rxnIdx});
        end
    end
end

% Show some example discordant reactions
discordantRxns = onreactionsS6WY(rhoS6WY == 0.8);
if ~isempty(discordantRxns)
    fprintf('\nExample DISCORDANT ON reactions (weight=0.8):\n');
    for i = 1:min(5, length(discordantRxns))
        rxnIdx = find(strcmp(model0.rxns, discordantRxns{i}));
        if ~isempty(rxnIdx)
            fprintf('  %s: %s\n', discordantRxns{i}, model0.rxnNames{rxnIdx});
        end
    end
end
%% Process "OFF" reactions (downregulated)
% Step 1: Get gene IDs for each category
baselineGenesOff = table2array(RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))<0, 1));
concordantGenesOff = table2array(offdownWY(:,1));  % PPAR-repressed that went down
discordantGenesOff = table2array(offupWY(:,1));    % PPAR targets that went down

% Step 2: Map each gene category to reactions separately
[rxnsBaselineOff, weightsBaselineOff] = mapGenesToReactions2(model0, baselineGenesOff, 1E-3);
[rxnsConcordantOff, weightsConcordantOff] = mapGenesToReactions2(model0, concordantGenesOff, 0.8E-3);
[rxnsDiscordantOff, weightsDiscordantOff] = mapGenesToReactions2(model0, discordantGenesOff, 1.2E-3);

% Step 3: Combine all reactions and weights
rxnListOff = [rxnsBaselineOff; rxnsConcordantOff; rxnsDiscordantOff];
weightListOff = [weightsBaselineOff; weightsConcordantOff; weightsDiscordantOff];

% Step 4: Handle reactions affected by multiple genes
[offreactionsS6WY, ~, icOff] = unique(rxnListOff);
kappaS6WY = zeros(length(offreactionsS6WY), 1);

% Aggregation: prioritize harder-to-turn-off (discordant > baseline > concordant)
for i = 1:length(offreactionsS6WY)
    rxnWeights = weightListOff(icOff == i);
    
    if any(rxnWeights == 1.2E-3)     % If any discordant PPAR gene (harder to turn off)
        kappaS6WY(i) = 1.2E-3;
    elseif any(rxnWeights == 0.8E-3) % If any concordant PPAR gene (easier to turn off)
        kappaS6WY(i) = 0.8E-3;
    else                              % Only baseline genes
        kappaS6WY(i) = 1E-3;
    end
end

fprintf('OFF reactions: %d unique reactions from %d total gene mappings\n', ...
    length(offreactionsS6WY), length(rxnListOff));
fprintf('  Baseline weight (1E-3): %d reactions\n', sum(kappaS6WY == 1E-3));
fprintf('  Concordant weight (0.8E-3): %d reactions\n', sum(kappaS6WY == 0.8E-3));
fprintf('  Discordant weight (1.2E-3): %d reactions\n', sum(kappaS6WY == 1.2E-3));

fprintf('Concordant genes (weight=0.8E-3 - PPAR-repressed that went DOWN): %d genes\n', length(concordantGenesOff));
if ~isempty(concordantGenesOff)
    fprintf('  Gene IDs: %s\n', num2str(concordantGenesOff(1:min(10,end))'));
    if length(concordantGenesOff) > 10
        fprintf('  ... and %d more\n', length(concordantGenesOff)-10);
    end
end

fprintf('Discordant genes (weight=1.2E-3 - PPAR targets that went DOWN): %d genes\n', length(discordantGenesOff));
if ~isempty(discordantGenesOff)
    fprintf('  Gene IDs: %s\n', num2str(discordantGenesOff(1:min(10,end))'));
    if length(discordantGenesOff) > 10
        fprintf('  ... and %d more\n', length(discordantGenesOff)-10);
    end
end

% Show some example concordant reactions
concordantRxnsOff = offreactionsS6WY(kappaS6WY == 0.8E-3);
if ~isempty(concordantRxnsOff)
    fprintf('\nExample CONCORDANT OFF reactions (weight=0.8E-3, easier to turn off):\n');
    for i = 1:min(5, length(concordantRxnsOff))
        rxnIdx = find(strcmp(model0.rxns, concordantRxnsOff{i}));
        if ~isempty(rxnIdx)
            fprintf('  %s: %s\n', concordantRxnsOff{i}, model0.rxnNames{rxnIdx});
        end
    end
end

% Show some example discordant reactions
discordantRxnsOff = offreactionsS6WY(kappaS6WY == 1.2E-3);
if ~isempty(discordantRxnsOff)
    fprintf('\nExample DISCORDANT OFF reactions (weight=1.2E-3, harder to turn off):\n');
    for i = 1:min(5, length(discordantRxnsOff))
        rxnIdx = find(strcmp(model0.rxns, discordantRxnsOff{i}));
        if ~isempty(rxnIdx)
            fprintf('  %s: %s\n', discordantRxnsOff{i}, model0.rxnNames{rxnIdx});
        end
    end
end


%% Obtain fluxes for each stage
minfluxflag = 1;
mode = 1;

%S6 all
[fluxr16a, growthr16a, objectiver16a] = constrain_flux_regulation(model0,... 
    onreactionsS6, offreactionsS6, kappaS6, rhoS6, [],[],minfluxflag);

%S6 WY baseline
[fluxr16WY, growthr16WY, objectiver16WY] = constrain_flux_regulation(model0,... 
    onreactionsS6WY, offreactionsS6WY, kappaS6WY, rhoS6WY, [],[],minfluxflag);

%S6 WY 2x
[fluxr16WY20, growthr16WY20, objectiver16WY20] = constrain_flux_regulation(model0,... 
    onreactionsS6WY, offreactionsS6WY, kappaS6WY20, rhoS6WY, rhoS6WY20,[],minfluxflag);

%S6 good
[fluxr16g, growthr16g, objectiver16g] = constrain_flux_regulation(model0,... 
    onreactionsS6g, offreactionsS6g, kappaS6g, rhoS6g, [],[],minfluxflag);

%S6 bad
[fluxr16b, growthr16b, objectiver16b] = constrain_flux_regulation(model0,... 
    onreactionsS6b, offreactionsS6b, kappaS6b, rhoS6b, [],[],minfluxflag);

%S5
[fluxr15, growthr15, objectiver15] = constrain_flux_regulation(model0,... 
    onreactionsS5, offreactionsS5, kappaS5, rhoS5, [],[],minfluxflag);

%S6 all
[fluxr16n, growthr16n, objectiver16n] = constrain_flux_regulation(modeln,... 
    onreactionsS6, offreactionsS6, kappaS6, rhoS6, [],[],minfluxflag);

%HI
onblank = [];
offblank = [];
kappahi = 1E-3;
rhohi = 1;

[fluxr1hi, growthr1hi, objectiver1hi] = constrain_flux_regulation(model0,... 
    onblank, offblank, kappahi, rhohi, [],[],minfluxflag);


%% WY flux table
%fluxtab6WY = table(fluxr15, fluxr16a, fluxr16WY20, fluxr1hi);
fluxtab6WY = table(fluxr16a, fluxr16WY20, fluxr1hi);

%fluxtab6WY.Properties.VariableNames = ["S5","S6","S6 WY 2x","HI"];
fluxtab6WY.Properties.VariableNames = ["S6","S6 WY 2x","HI"];

%% WY PCA
fluxtabWY = table2array(fluxtab6WY);
[fluxcoeffWY, fluxscoresWY] = pca(fluxtabWY);
comp1scoresWY = fluxcoeffWY(:,1);
comp2scoresWY = fluxcoeffWY(:,2);

fig = figure();
hold on
fontsize(fig, 20, "points")
scatter(comp1scoresWY(1),comp2scoresWY(1),75,'k','filled')
scatter(comp1scoresWY(2),comp2scoresWY(2),75,'c','filled')
scatter(comp1scoresWY(3),comp2scoresWY(3),75,'b','filled')
%scatter(comp1scoresWY(4),comp2scoresWY(4),'m','filled')
%legend('S5','S6','S6 WY 2x','Human islets')
legend('S6','S6 WY 20%x','Human islets')
title('PCA')
xlabel('PC1')
ylabel('PC2')

%% Good v bad S6 table
fluxtab6A = table(fluxr16a, fluxr16g, fluxr16b, fluxr1hi);

% fluxtabA.Properties.VariableNames = ["S0","S1","S2","S3","S4","S6","S6 good","S6 bad","HI"];
%"S5",
% fluxtab6A.Properties.VariableNames = ["S5","S6","S6 good","S6 bad","HI"];
fluxtab6A.Properties.VariableNames = ["S6","S6 good","S6 bad","HI"];

%% PCA on flux values
% fluxtabA = table2array(fluxtabA);
% [fluxcoeffA, fluxscoresA] = pca(fluxtabA);
% comp1scoresA = fluxcoeffA(:,1);
% comp2scoresA = fluxcoeffA(:,2); 

fluxtab6A = table2array(fluxtab6A);
[fluxcoeff6A, fluxscores6A] = pca(fluxtab6A);
comp1scores6A = fluxcoeff6A(:,1);
comp2scores6A = fluxcoeff6A(:,2);

%% 

fig2 = figure(2);
hold on
fontsize(fig2, 20, "points")
scatter(comp1scores6A(1),comp2scores6A(1),120,'c', 'filled')
scatter(comp1scores6A(2),comp2scores6A(2),75,'g','filled')
scatter(comp1scores6A(3),comp2scores6A(3),75,'r','filled')
scatter(comp1scores6A(4),comp2scores6A(4),75,'k','filled')
legend('S6 all','S6 good','S6 poor','Human Islets')
title('PCA')
xlabel('PC1')
ylabel('PC2')

%% KI of off reactions

flux6KIA = zeros(3742,length(offreactionsS6));
growth6KIA = zeros(3742,length(offreactionsS6));
objective6KIA = zeros(3742,length(offreactionsS6));

for i=1:length(offreactionsS6)
    offKI6A = offreactionsS6;
    offKI6A(i) = [];
    kappaKI6A = kappaS6;
    kappaKI6A(i) = 1E-3;

    [flux6KIA(:,i), growth6KIA(:,i), objective6KIA(:,i)] = constrain_flux_regulation(model0,... 
    onreactionsS6, offKI6A, kappaKI6A, rhoS6, [],[],minfluxflag);
end

%% PCA on KI screen w/ HI and S6
%fluxtab6A = table(fluxr15, fluxr16a, fluxr1hi);
fluxtab6A = table(fluxr16a, fluxr1hi);
fluxtabKIA = table(flux6KIA);
flux6KItabA = [fluxtab6A fluxtabKIA];
flux6_KIA = table2array(flux6KItabA);

[fluxcoeffKI6HIA, fluxscoresKI6HIA] = pca(flux6_KIA);
comp1KI6HIA = fluxcoeffKI6HIA(:,1);
comp2KI6HIA = fluxcoeffKI6HIA(:,2); 

%% PCA on KI screen w/ HI and S6 5x

flux6KItab5A = [fluxtab6A flux6KI5A];

[fluxcoeffKI6HI5A, fluxscoresKI6HI5A] = pca(flux6KItab5A);
comp1KI6HI5A = fluxcoeffKI6HI5A(:,1);
comp2KI6HI5A = fluxcoeffKI6HI5A(:,2); 
%% 

%Plot
figure(10)
hold on
for i= 1:length(comp1KI6HIA)
    scatter(comp1KI6HIA(i),comp2KI6HIA(i),'filled')
    %legend('S6','HI',offreactionsS6(1:i-2))
end
%% 

fig3 = figure(11);
hold on
fontsize(fig3, 20, "points")
scatter(comp1KI6HIA(1),comp2KI6HIA(1),75,'c','filled')
scatter(comp1KI6HIA(2),comp2KI6HIA(2),75,'k','filled')
scatter(comp1KI6HIA(445),comp2KI6HIA(445),75,'m','filled')
legend('S6','Human Islets','NMNAT3 Knock-in')
title('PCA')
xlabel('PC1')
ylabel('PC2')

%% Nicotinamide flux table
fluxtab6n = table(fluxr16a, fluxr16n, fluxr1hi);

%fluxtab6WY.Properties.VariableNames = ["S5","S6","S6 WY 2x","HI"];
fluxtab6n.Properties.VariableNames = ["S6","S6 NAD+ supplement","HI"];

%% Nicotinamide PCA
fluxtabn = table2array(fluxtab6n);
[fluxcoeffn, fluxscoresn] = pca(fluxtabn);
comp1scoresn = fluxcoeffn(:,1);
comp2scoresn = fluxcoeffn(:,2);

fig4 = figure(4);
hold on
fontsize(fig4, 20, "points")
scatter(comp1scoresn(1),comp2scoresn(1),150,'k','filled')
scatter(comp1scoresn(2),comp2scoresn(2),75,'c','filled')
scatter(comp1scoresn(3),comp2scoresn(3),150,'b','filled')
%scatter(comp1scoresn(4),comp2scoresn(4),'m','filled')
%legend('S5','S6','S6 WY 2x','Human islets')
legend('S6','S6 NAD+ supplement','Human islets')
title('PCA')
xlabel('PC1')
ylabel('PC2')
%% 
fluxdiff6 = fluxr16a - flux6KIA(:,443);
fluxdifftab6 = table(model0.rxnNames, fluxdiff6);

%S6
fluxind6 = find(fluxdiff6~=0);
fluxrxns6 = fluxdifftab6(fluxind6,:);
fluxind6_5 = find(abs(fluxdiff6)>0.5);
fluxrxns6_5 = fluxdifftab6(fluxind6_5,:);
fluxind6_1 = find(abs(fluxdiff6)>0.01);
fluxrxns6_1 = fluxdifftab6(fluxind6_1,:);

% clims = [-1 1];
% imagesc(table2array(fluxrxns6(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns6_5(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns6_1(:,2)),clims)
% colorbar

