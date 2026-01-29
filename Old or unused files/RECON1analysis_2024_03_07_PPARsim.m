initCobraToolbox %load COBRA
%% 

load('C:\Users\jlkin\Downloads\RECON1.mat'); %load rconstruction
model = RECON1;

%% 
%Set ATP production as objective function
modelATP = RECON1;
%modelATP = changeObjective(modelATP, 'NaKt');
  modelATP = addExchangeRxn(modelATP,{'atp_c'},0,100); 
   modelATP.c(find(modelATP.c)) = 0; % sets any other objective to 0
   modelATP.c(end) = 1;
% modelATP = changeObjective(modelATP, 'biomass');
%% Remove zero expressed genes
%Load file with gene expression data for S6 and HI
HI6geneids = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\endgenes.csv');


%Load file with gene ids of zero expessed genes
zerogeneids = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\zerogenes.csv');
zeroidsmat = table2array(zerogeneids);
zeroidsmat(isnan(zeroidsmat)) = [];
recongeneids = regexprep(RECON1.genes, '_\S*$', ''); %Remove compartment notation for matching
recongeneids = str2double(recongeneids);
zeroidind = ismember(recongeneids,zeroidsmat); 
zeroinds = find(zeroidind ==1); %Find indices for 0 genes
RECON0genes = RECON1.genes(zeroinds); %Generate list of 0 expressed genes

[model0, hasEffect0, constrRxnNames0, deletedGenes0] = deleteModelGenes(modelATP, RECON0genes);
%% Load differentially expressed genes from DESeq2
% HI vs S6
ddsgenes = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\ddsgenes.csv');
ddsgenesid = ddsgenes(:,1);
ddsgenesmat = table2array(ddsgenesid);
diffgeneind = ismember(ddsgenesmat,recongeneids);
diffind = find(diffgeneind==1); %Find indices of dds table for differentially expressed genes in the model
RECONddsgenes = ddsgenes(diffind,:); %New table of DESeq output for genes in model
% writetable(RECONddsgenes,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenes.csv')

% HI vs S5
ddsgenesS5 = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\ddsgenesS5.csv');
ddsgenesidS5 = ddsgenesS5(:,1);
ddsgenesmatS5 = table2array(ddsgenesidS5);
diffgeneindS5 = ismember(ddsgenesmatS5,recongeneids);
diffindS5 = find(diffgeneindS5==1); 
RECONddsgenesS5 = ddsgenesS5(diffindS5,:); 

%% WY downstream genes
%DEseq results
ddsgenesWY = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\PPARexddsgenes.csv');
ddsgenesidWY = ddsgenesWY(:,1);
ddsgenesmatWY = table2array(ddsgenesidWY);
diffgeneindWY = ismember(ddsgenesmatWY,recongeneids);
diffindWY = find(diffgeneindWY==1); %Find indices of dds table for differentially expressed genes in the model
RECONddsgenesWY = ddsgenesWY(diffindWY,:); %New table of DESeq output for genes in model

%WY upregulated
upWY = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\PPARupgenes.csv');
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
downWY = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\PPARdowngenes.csv');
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

%% %% HI vs S5
% HI vs S5
ddsgenesS5 = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\ddsgenesS5.csv');
ddsgenesidS5 = ddsgenesS5(:,1);
ddsgenesmatS5 = table2array(ddsgenesidS5);
diffgeneindS5 = ismember(ddsgenesmatS5,recongeneids);
diffindS5 = find(diffgeneindS5==1); 
RECONddsgenesS5 = ddsgenesS5(diffindS5,:); 


RECONddsgenesS5 = sortrows(RECONddsgenesS5);
onreactionsTS5 = RECONddsgenesS5(table2array(RECONddsgenesS5(:,3))>0,1);
rhoTS5 = RECONddsgenesS5(table2array(RECONddsgenesS5(:,3))>0,3);
RindonS5 = ismember(recongeneids,table2array(onreactionsTS5));
onreactionsS5 = model0.genes(RindonS5);
sorttab = [onreactionsS5, regexprep(onreactionsS5, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
onreactionsS5 = onreactionsS5(sortind,:);
lenonS5 = 1:length(onreactionsS5);
[~, iaon5, ~] = unique(regexprep(onreactionsS5, '_\S*$', ''));
onindS5 = setdiff(lenonS5, iaon5');
rhoS5 = [rhoTS5(1:onindS5(1)-1,1);rhoTS5(onindS5(1)-1,1);rhoTS5(onindS5(1):height(rhoTS5),1)];
for i=2:length(onindS5)
    rhoS5 = [rhoS5(1:onindS5(i)-1,1);rhoS5(onindS5(i),1);rhoS5(onindS5(i):height(rhoS5),1)];
end
%rhoS5 = [rhoS5; rhoS5(501,1)];
rhoS5 = table2array(rhoS5);

offreactionsTS5 = RECONddsgenesS5(table2array(RECONddsgenesS5(:,3))<-0,1);
kappaTS5 = RECONddsgenesS5(table2array(RECONddsgenesS5(:,3))<-0,3);
RindoffS5 = ismember(recongeneids,table2array(offreactionsTS5));
offreactionsS5 = model0.genes(RindoffS5);
sorttab = [offreactionsS5, regexprep(offreactionsS5, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[sortvalues, sortind] = sortrows(sorttab2);
offreactionsS5 = offreactionsS5(sortind,:);
lenoffS5 = 1:length(offreactionsS5);
[c, iaoff5, ic] = unique(regexprep(offreactionsS5, '_\S*$', ''));
offindS5 = setdiff(lenoffS5, iaoff5');
kappaS5 = [kappaTS5(1:offindS5(1)-1,1);kappaTS5(offindS5(1)-1,1);kappaTS5(offindS5(1):height(kappaTS5),1)];
for i=2:length(offindS5)
    kappaS5 = [kappaS5(1:offindS5(i)-1,1);kappaS5(offindS5(i)-1,1);kappaS5(offindS5(i):height(kappaS5),1)];
end
kappaS5 = table2array(kappaS5);

%% HI vs S6 all
RECONddsgenes = sortrows(RECONddsgenes);
onreactionsTS6 = RECONddsgenes(table2array(RECONddsgenes(:,3))>0,1);
rhoTS6 = RECONddsgenes(table2array(RECONddsgenes(:,3))>0,3);
RindonS6 = ismember(recongeneids,table2array(onreactionsTS6));
onreactionsS6 = model0.genes(RindonS6);
sorttab = [onreactionsS6, regexprep(onreactionsS6, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
onreactionsS6 = onreactionsS6(sortind,:);
lenonS6 = 1:length(onreactionsS6);
[~, iaon6, ~] = unique(regexprep(onreactionsS6, '_\S*$', ''));
onindS6 = setdiff(lenonS6, iaon6');
rhoS6 = [rhoTS6(1:onindS6(1)-1,1);rhoTS6(onindS6(1)-1,1);rhoTS6(onindS6(1):height(rhoTS6),1)];
for i=2:length(onindS6)
    rhoS6 = [rhoS6(1:onindS6(i)-1,1);rhoS6(onindS6(i),1);rhoS6(onindS6(i):height(rhoS6),1)];
end
rhoS6 = table2array(rhoS6);

offreactionsTS6 = RECONddsgenes(table2array(RECONddsgenes(:,3))<0,1);
kappaTS6 = RECONddsgenes(table2array(RECONddsgenes(:,3))<0,3);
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

%% HI vs S6 WY sim baseline
RECONddsgenesWY = sortrows(RECONddsgenesWY);
onupWY.Properties.VariableNames(2) = "log2FoldChange";
ondownWY.Properties.VariableNames(2) = "log2FoldChange";
onreactionsTS6WY = [RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))>0,1);onupWY(:,1);ondownWY(:,1)];
rhoTS6WY = [RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))>0,3);onupWY(:,2);ondownWY(:,2)];
RindonS6WY = ismember(recongeneids,table2array(onreactionsTS6WY));
onreactionsS6WY = model0.genes(RindonS6WY);
sorttab = [onreactionsS6WY, regexprep(onreactionsS6WY, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
onreactionsS6WY = onreactionsS6WY(sortind,:);
lenonS6WY = 1:length(onreactionsS6WY);
[~, iaon6WY, ~] = unique(regexprep(onreactionsS6WY, '_\S*$', ''));
onindS6WY = setdiff(lenonS6WY, iaon6WY');
rhoS6WY = [rhoTS6WY(1:onindS6WY(1)-1,1);rhoTS6WY(onindS6WY(1)-1,1);rhoTS6WY(onindS6WY(1):height(rhoTS6WY),1)];
for i=2:length(onindS6WY)
    rhoS6WY = [rhoS6WY(1:onindS6WY(i)-1,1);rhoS6WY(onindS6WY(i),1);rhoS6WY(onindS6WY(i):height(rhoS6WY),1)];
end
rhoS6WY = table2array(rhoS6WY);

offupWY.Properties.VariableNames(2) = "log2FoldChange";
offdownWY.Properties.VariableNames(2) = "log2FoldChange";
offreactionsTS6WY = [RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))<0,1);offdownWY(:,1);offupWY(:,1)];
kappaTS6WY = [RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))<0,3);offdownWY(:,2);offupWY(:,2)];
RindoffS6WY = ismember(recongeneids,table2array(offreactionsTS6WY));
offreactionsS6WY = model0.genes(RindoffS6WY);
sorttab = [offreactionsS6WY, regexprep(offreactionsS6WY, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
offreactionsS6WY = offreactionsS6WY(sortind,:);
lenoffS6WY = 1:length(offreactionsS6WY);
[~, iaoff6WY, ~] = unique(regexprep(offreactionsS6WY, '_\S*$', ''));
offindS6WY = setdiff(lenoffS6WY, iaoff6WY');
kappaS6WY = [kappaTS6WY(1:offindS6WY(1)-1,1);kappaTS6WY(offindS6WY(1)-1,1);kappaTS6WY(offindS6WY(1)-1,1);kappaTS6WY(offindS6WY(1):height(kappaTS6WY),1)];
for i=3:length(offindS6WY)
    kappaS6WY = [kappaS6WY(1:offindS6WY(i)-1,1);kappaS6WY(offindS6WY(i)-1,1);kappaS6WY(offindS6WY(i):height(kappaS6WY),1)];
end
kappaS6WY = table2array(kappaS6WY);

%% %% HI vs S6 WY sim 2x
rhoTS6WY20 = [RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))>0,3);2.*onupWY(:,2);0.5.*ondownWY(:,2)];
rhoS6WY20 = [rhoTS6WY20(1:onindS6WY(1)-1,1);rhoTS6WY20(onindS6WY(1)-1,1);rhoTS6WY20(onindS6WY(1):height(rhoTS6WY20),1)];
for i=2:length(onindS6WY)
    rhoS6WY20 = [rhoS6WY20(1:onindS6WY(i)-1,1);rhoS6WY20(onindS6WY(i),1);rhoS6WY20(onindS6WY(i):height(rhoS6WY20),1)];
end
rhoS6WY20 = table2array(rhoS6WY20);

kappaTS6WY20 = [RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))<0,3);0.5.*offdownWY(:,2);2.*offupWY(:,2)];
kappaS6WY20 = [kappaTS6WY20(1:offindS6WY(1)-1,1);kappaTS6WY20(offindS6WY(1)-1,1);kappaTS6WY20(offindS6WY(1)-1,1);kappaTS6WY20(offindS6WY(1):height(kappaTS6WY20),1)];
for i=3:length(offindS6WY)
    kappaS6WY20 = [kappaS6WY20(1:offindS6WY(i)-1,1);kappaS6WY20(offindS6WY(i)-1,1);kappaS6WY20(offindS6WY(i):height(kappaS6WY20),1)];
end
kappaS6WY20 = table2array(kappaS6WY20);



%% Set reaction bounds
% model0 = changeRxnBounds(model0,'GLCt1',-8.11,'l');
% model0 = changeRxnBounds(model0,'GLCt1',0,'u');

%NEAA media components
model0 = changeRxnBounds(model0,'EX_ala__L_e',-0.134,'l'); %Alanine
model0 = changeRxnBounds(model0,'EX_gly_e',-0.134,'l'); %Glycine
model0 = changeRxnBounds(model0,'EX_asn__L_e',-0.204,'l'); %Asparagine
model0 = changeRxnBounds(model0,'EX_gln__L_e',-2.08,'l'); %Glutamine
model0 = changeRxnBounds(model0,'EX_asp__L_e',-0.204,'l'); %Aspartate
model0 = changeRxnBounds(model0,'EX_glu__L_e',-0.134,'l'); %Glutamate from glutamic acid in media
model0 = changeRxnBounds(model0,'EX_pro__L_e',-0.204,'l'); %Proline
model0 = changeRxnBounds(model0,'EX_ser__L_e',-0.409,'l'); %Serine

%MCDB131 componenents not in NEAAs
model0 = changeRxnBounds(model0,'EX_arg__L_e',-0.3,'l'); %Arginine
model0 = changeRxnBounds(model0,'EX_cysi__L_e',-0.199,'l'); %Cysteine dihydrochloride in place of hydrochloride
model0 = changeRxnBounds(model0,'EX_his__L_e',-0.2,'l'); %Histadine
model0 = changeRxnBounds(model0,'EX_ile__L_e',-0.504,'l'); %Isoleucine
model0 = changeRxnBounds(model0,'EX_leu__L_e',-1,'l'); %Leucine
model0 = changeRxnBounds(model0,'EX_lys__L_e',-0.995,'l'); %Lysine
model0 = changeRxnBounds(model0,'EX_met__L_e',-0.101,'l'); %Methionine
model0 = changeRxnBounds(model0,'EX_phe__L_e',-0.2,'l'); %Phenylalanine
model0 = changeRxnBounds(model0,'EX_thr__L_e',-0.101,'l'); %Threonine
model0 = changeRxnBounds(model0,'EX_trp__L_e',-0.02,'l'); %Tryptophan
model0 = changeRxnBounds(model0,'EX_tyr__L_e',-0.1,'l'); %Tyrosine
model0 = changeRxnBounds(model0,'EX_val__L_e',-1,'l'); %Valine

model0 = changeRxnBounds(model0,'EX_btn_e',-0.00003,'l'); %Biotin
model0 = changeRxnBounds(model0,'EX_chol_e',-0.1,'l'); %Choline from choline chloride
model0 = changeRxnBounds(model0,'EX_cl_e',-0.1,'l'); %Chloride from choline chloride
model0 = changeRxnBounds(model0,'EX_pnto__R_e',-0.05,'l'); %2x pantothenate from calcium pnto
model0 = changeRxnBounds(model0,'EX_fol_e',-0.0012,'l'); %Folate conc based on folinic acid
model0 = changeRxnBounds(model0,'EX_ncam_e',-0.05,'l'); %Nicotinamide/niacinamide
model0 = changeRxnBounds(model0,'EX_pydxn_e',-0.01,'l'); %Pyridoxine from pyridoxine hydrochloride
model0 = changeRxnBounds(model0,'EX_ribflv_e',-0.00001,'l'); %Riboflavin
model0 = changeRxnBounds(model0,'EX_thm_e',-0.01,'l'); %Thiamine
model0 = changeRxnBounds(model0,'EX_inost_e',-0.04,'l'); %i-Inisotol/myo-Inisotol

model0 = changeRxnBounds(model0,'EX_glc__D_e',-20,'l');
model0 = changeRxnBounds(model0,'EX_glc__D_e',0,'u');
%model0 = changeRxnBounds(model0,'EX_gly_e',-10.03,'l');

model0 = changeRxnBounds(model0,'EX_o2_e',-1000,'l');
model0 = changeRxnBounds(model0,'EX_o2_e',-0.0018,'u');


%% Obtain fluxes for each stage
minfluxflag = 1;
%S6 5x
%[fluxr16, growthr16, objectiver16] = constrain_flux_regulation(model0,... 
%    onreactions, offreactions, kappa, rho);

%S6 all
[fluxr16a, growthr16a, objectiver16a] = constrain_flux_regulation(model0,... 
    onreactionsS6, offreactionsS6, kappaS6, rhoS6, [],[],minfluxflag);

%S6 WY baseline
[fluxr16WY, growthr16WY, objectiver16WY] = constrain_flux_regulation(model0,... 
    onreactionsS6WY, offreactionsS6WY, kappaS6WY, rhoS6WY, [],[],minfluxflag);

%S6 WY 2x
[fluxr16WY20, growthr16WY20, objectiver16WY20] = constrain_flux_regulation(model0,... 
    onreactionsS6WY, offreactionsS6WY, kappaS6WY20, rhoS6WY, rhoS6WY20,[],minfluxflag);

%S5
[fluxr15, growthr15, objectiver15] = constrain_flux_regulation(model0,... 
    onreactionsS5, offreactionsS5, kappaS5, rhoS5, [],[],minfluxflag);

%HI
onblank = [];
offblank = [];
kappahi = 1E-3;
rhohi = 1;

[fluxr1hi, growthr1hi, objectiver1hi] = constrain_flux_regulation(model0,... 
    onblank, offblank, kappahi, rhohi, [],[],minfluxflag);


%% WY flux table
fluxtab6WY = table(fluxr15, fluxr16a, fluxr16WY20, fluxr1hi);

fluxtab6WY.Properties.VariableNames = ["S5","S6","S6 WY 2x","HI"];

%% WY PCA
fluxtabWY = table2array(fluxtab6WY);
[fluxcoeffWY, fluxscoresWY] = pca(fluxtabWY);
comp1scoresWY = fluxcoeffWY(:,1);
comp2scoresWY = fluxcoeffWY(:,2);

hold on
%scatter(comp1scoresWY(1),comp2scoresWY(1),75,'k','filled')
scatter(comp1scoresWY(2),comp2scoresWY(2),'c','filled')
scatter(comp1scoresWY(3),comp2scoresWY(3),'b','filled')
scatter(comp1scoresWY(4),comp2scoresWY(4),'m','filled')
%legend('S5','S6','S6 WY 2x','Human islets')
title('PCA')
xlabel('PC1')
ylabel('PC2')


