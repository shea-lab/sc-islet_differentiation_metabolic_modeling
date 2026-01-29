%% Initialization. Make sure everything you need is in one folder

cd('C:\Users\matt-\cobratoolbox') %change this to your COBRA install
initCobraToolbox %load COBRA

selpath = uigetdir('','Select the directory with all of your files'); %select directory containing your files
cd(selpath); %make that directory the current directory
load('RECON1.mat'); %load rconstruction
model = RECON1;

model = generateRules(model); %Need to convert the gene-rxn rules

%% 
%Set ATP production as objective function
modelATP = RECON1;
modelATP = generateRules(modelATP);
%modelATP = changeObjective(modelATP, 'NaKt');
  modelATP = addExchangeRxn(modelATP,{'atp_c'},0,100); 
   modelATP.c(find(modelATP.c)) = 0; % sets any other objective to 0
   modelATP.c(end) = 1;
% modelATP = changeObjective(modelATP, 'biomass');
%% 
modelCa = RECON1;
modelCa = changeObjective(modelCa, 'EX_ca2_e');
%% 
multimod = modelATP;
%multimod = addExchangeRxn(multimod,{'atp_c'},0,100); 
multimod = changeObjective(multimod, {'EX_atp_c','EX_ca2_e'});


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
 fprintf('Deleted %d genes\n', length(deletedGenes0));
fprintf('Affected %d reactions\n', sum(hasEffect0));
% [model0, hasEffect0, constrRxnNames0, deletedGenes0] = deleteModelGenes(modelCa, RECON0genes);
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

%% %% HI vs S5
% HI vs S5
ddsgenesS5 = readtable('ddsgenesS5.csv');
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
%% %% HI vs S6 good
RECONddsgenes6g = sortrows(RECONddsgenes6g);
onreactionsTS6g = RECONddsgenes6g(table2array(RECONddsgenes6g(:,3))>0,1);
rhoTS6g = RECONddsgenes6g(table2array(RECONddsgenes6g(:,3))>0,3);
RindonS6g = ismember(recongeneids,table2array(onreactionsTS6g));
onreactionsS6g = model0.genes(RindonS6g);
sorttab = [onreactionsS6g, regexprep(onreactionsS6g, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
onreactionsS6g = onreactionsS6g(sortind,:);
lenonS6g = 1:length(onreactionsS6g);
[~, iaon6g, ~] = unique(regexprep(onreactionsS6g, '_\S*$', ''));
onindS6g = setdiff(lenonS6g, iaon6g');
rhoS6g = [rhoTS6g(1:onindS6g(1)-1,1);rhoTS6g(onindS6g(1)-1,1);rhoTS6g(onindS6g(1):height(rhoTS6g),1)];
for i=2:length(onindS6g)
    rhoS6g = [rhoS6g(1:onindS6g(i)-1,1);rhoS6g(onindS6g(i),1);rhoS6g(onindS6g(i):height(rhoS6g),1)];
end
rhoS6g = table2array(rhoS6g);

offreactionsTS6g = RECONddsgenes6g(table2array(RECONddsgenes6g(:,3))<0,1);
kappaTS6g = RECONddsgenes6g(table2array(RECONddsgenes6g(:,3))<0,3);
RindoffS6g = ismember(recongeneids,table2array(offreactionsTS6g));
offreactionsS6g = model0.genes(RindoffS6g);
sorttab = [offreactionsS6g, regexprep(offreactionsS6g, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
offreactionsS6g = offreactionsS6g(sortind,:);
lenoffS6g = 1:length(offreactionsS6g);
[~, iaoff6g, ~] = unique(regexprep(offreactionsS6g, '_\S*$', ''));
offindS6g = setdiff(lenoffS6g, iaoff6g');
kappaS6g = [kappaTS6g(1:offindS6g(1)-1,1);kappaTS6g(offindS6g(1)-1,1);kappaTS6g(offindS6g(1)-1,1);kappaTS6g(offindS6g(1):height(kappaTS6g),1)];
for i=3:length(offindS6g)
    kappaS6g = [kappaS6g(1:offindS6g(i)-1,1);kappaS6g(offindS6g(i)-1,1);kappaS6g(offindS6g(i):height(kappaS6g),1)];
end
kappaS6g = table2array(kappaS6g);

%% %% HI vs S6 bad
RECONddsgenes6b = sortrows(RECONddsgenes6b);
onreactionsTS6b = RECONddsgenes6b(table2array(RECONddsgenes6b(:,3))>0,1);
rhoTS6b = RECONddsgenes6b(table2array(RECONddsgenes6b(:,3))>0,3);
RindonS6b = ismember(recongeneids,table2array(onreactionsTS6b));
onreactionsS6b = model0.genes(RindonS6b);
sorttab = [onreactionsS6b, regexprep(onreactionsS6b, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
onreactionsS6b = onreactionsS6b(sortind,:);
lenonS6b = 1:length(onreactionsS6b);
[~, iaon6b, ~] = unique(regexprep(onreactionsS6b, '_\S*$', ''));
onindS6b = setdiff(lenonS6b, iaon6b');
rhoS6b = [rhoTS6b(1:onindS6b(1)-1,1);rhoTS6b(onindS6b(1)-1,1);rhoTS6b(onindS6b(1):height(rhoTS6b),1)];
for i=2:length(onindS6b)
    rhoS6b = [rhoS6b(1:onindS6b(i)-1,1);rhoS6b(onindS6b(i),1);rhoS6b(onindS6b(i):height(rhoS6b),1)];
end
rhoS6b = table2array(rhoS6b);

offreactionsTS6b = RECONddsgenes6b(table2array(RECONddsgenes6b(:,3))<0,1);
kappaTS6b = RECONddsgenes6b(table2array(RECONddsgenes6b(:,3))<0,3);
RindoffS6b = ismember(recongeneids,table2array(offreactionsTS6b));
offreactionsS6b = model0.genes(RindoffS6b);
sorttab = [offreactionsS6b, regexprep(offreactionsS6b, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
offreactionsS6b = offreactionsS6b(sortind,:);
lenoffS6b = 1:length(offreactionsS6b);
[~, iaoff6b, ~] = unique(regexprep(offreactionsS6b, '_\S*$', ''));
offindS6b = setdiff(lenoffS6b, iaoff6b');
kappaS6b = [kappaTS6b(1:offindS6b(1)-1,1);kappaTS6b(offindS6b(1)-1,1);kappaTS6b(offindS6b(1):height(kappaTS6b),1)];
for i=2:length(offindS6b)
    kappaS6b = [kappaS6b(1:offindS6b(i)-1,1);kappaS6b(offindS6b(i)-1,1);kappaS6b(offindS6b(i):height(kappaS6b),1)];
end
kappaS6b = table2array(kappaS6b);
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

%% %% HI vs S6 WY sim 20%x
rhoTS6WY20 = [RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))>0,3);1.2.*onupWY(:,2);0.8.*ondownWY(:,2)];
rhoS6WY20 = [rhoTS6WY20(1:onindS6WY(1)-1,1);rhoTS6WY20(onindS6WY(1)-1,1);rhoTS6WY20(onindS6WY(1):height(rhoTS6WY20),1)];
for i=2:length(onindS6WY)
    rhoS6WY20 = [rhoS6WY20(1:onindS6WY(i)-1,1);rhoS6WY20(onindS6WY(i),1);rhoS6WY20(onindS6WY(i):height(rhoS6WY20),1)];
end
rhoS6WY20 = table2array(rhoS6WY20);

kappaTS6WY20 = [RECONddsgenesWY(table2array(RECONddsgenesWY(:,3))<0,3);0.8.*offdownWY(:,2);1.2.*offupWY(:,2)];
kappaS6WY20 = [kappaTS6WY20(1:offindS6WY(1)-1,1);kappaTS6WY20(offindS6WY(1)-1,1);kappaTS6WY20(offindS6WY(1)-1,1);kappaTS6WY20(offindS6WY(1):height(kappaTS6WY20),1)];
for i=3:length(offindS6WY)
    kappaS6WY20 = [kappaS6WY20(1:offindS6WY(i)-1,1);kappaS6WY20(offindS6WY(i)-1,1);kappaS6WY20(offindS6WY(i):height(kappaS6WY20),1)];
end
kappaS6WY20 = table2array(kappaS6WY20);



%% Set reaction bounds
% model0 = changeRxnBounds(model0,'GLCt1',-8.11,'l');
% model0 = changeRxnBounds(model0,'GLCt1',0,'u');

% %NEAA media components
model0 = changeRxnBounds(model0,'EX_ala__L_e',-0.134,'l'); %Alanine
model0 = changeRxnBounds(model0,'EX_gly_e',-0.134,'l'); %Glycine
model0 = changeRxnBounds(model0,'EX_asn__L_e',-0.204,'l'); %Asparagine
model0 = changeRxnBounds(model0,'EX_gln__L_e',-2.08,'l'); %Glutamine
model0 = changeRxnBounds(model0,'EX_asp__L_e',-0.204,'l'); %Aspartate
model0 = changeRxnBounds(model0,'EX_glu__L_e',-0.134,'l'); %Glutamate from glutamic acid in media
model0 = changeRxnBounds(model0,'EX_pro__L_e',-0.204,'l'); %Proline
model0 = changeRxnBounds(model0,'EX_ser__L_e',-0.409,'l'); %Serine
% 
%% 
% %MCDB131 componenents not in NEAAs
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
%% 
% 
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
%% 

model0 = changeRxnBounds(model0,'EX_glc__D_e',-8.11,'l');
%model0 = changeRxnBounds(model0,'EX_glc__D_e',100,'u');

%model0 = changeRxnBounds(model0,'EX_gly_e',-10.03,'l');
%% 

 model0 = changeRxnBounds(model0,'EX_o2_e',-1000,'l');
 model0 = changeRxnBounds(model0,'EX_o2_e',-0.0018,'u'); %yes for good v bad
% model0 = changeRxnBounds(model0,'EX_o2_e',-0.0018,'u'); %no for WY
 
%% Nicotinamide supplement
modeln = changeRxnBounds(model0,'EX_ncam_e',-10,'l'); %Nicotinamide/niacinamide
model0 = addExchangeRxn(model0,{'nmn_c'},0,100);
modeln = changeRxnBounds(model0,'EX_nmn_c',-10,'l'); %Nicotinamide/niacinamide

%% Obtain fluxes for each stage
minfluxflag = 1;
%S6 5x
%[fluxr16, growthr16, objectiver16] = constrain_flux_regulation(model0,... 
%    onreactions, offreactions, kappa, rho);

%S6 all
[fluxr16a, growthr16a, objectiver16a] = constrain_flux_regulation(model0,... 
    onreactionsS6, offreactionsS6, kappaS6, rhoS6, [],0,minfluxflag);

%S6 WY baseline
[fluxr16WY, growthr16WY, objectiver16WY] = constrain_flux_regulation(model0,... 
    onreactionsS6WY, offreactionsS6WY, kappaS6WY, rhoS6WY, [],0,minfluxflag);

%S6 WY 2x
[fluxr16WY20, growthr16WY20, objectiver16WY20] = constrain_flux_regulation(model0,... 
    onreactionsS6WY, offreactionsS6WY, kappaS6WY20, rhoS6WY, rhoS6WY20,0,minfluxflag);

%S6 good
[fluxr16g, growthr16g, objectiver16g] = constrain_flux_regulation(model0,... 
    onreactionsS6g, offreactionsS6g, kappaS6g, rhoS6g, [],0,minfluxflag);

%S6 bad
[fluxr16b, growthr16b, objectiver16b] = constrain_flux_regulation(model0,... 
    onreactionsS6b, offreactionsS6b, kappaS6b, rhoS6b, [],0,minfluxflag);

%S5
[fluxr15, growthr15, objectiver15] = constrain_flux_regulation(model0,... 
    onreactionsS5, offreactionsS5, kappaS5, rhoS5, [],0,minfluxflag);

%S6 all
[fluxr16n, growthr16n, objectiver16n] = constrain_flux_regulation(modeln,... 
    onreactionsS6, offreactionsS6, kappaS6, rhoS6, [],0,minfluxflag);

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

%% Good v bad S6 table with no S6 all
fluxtab6A = table(fluxr16g, fluxr16b, fluxr1hi);

% fluxtabA.Properties.VariableNames = ["S0","S1","S2","S3","S4","S6","S6 good","S6 bad","HI"];
%"S5",
% fluxtab6A.Properties.VariableNames = ["S5","S6","S6 good","S6 bad","HI"];
fluxtab6A.Properties.VariableNames = ["S6 good","S6 bad","HI"];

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
legend('S6 good','S6 poor','Human Islets')
title('PCA')
xlabel('PC1')
ylabel('PC2')