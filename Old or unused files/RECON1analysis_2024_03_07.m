initCobraToolbox %load COBRA
%% 

load('C:\Users\jlkin\Downloads\RECON1.mat'); %load rconstruction
model = RECON1;

%% 
%Set ATP production as objective function
modelATP = RECON1;
modelATP = changeObjective(modelATP, 'ATPS4m');
%% Change objective
model0 = changeObjective(model0, 'S6T14g');
%% Remove zero expressed genes
%Load file with gene expression data for S6 and HI
HI6geneids = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\endgenes.csv');

%Tables of gene expression data
% HI6ids = HI6geneids(:,1);
% HI6ids = table2array(HI6ids);
% HIexp = HI6geneids(:,2:7);
% S6exp = HI6geneids(:,8:13);
% 
% exptab = table2array(HI6geneids(:,2:13));
% [expcoeff, expscores] = pca(exptab);
% comp1sco = expscores(:,1);
% comp2sco = expscores(:,2); 
% 
% figure(1)
% hold on
% scatter(comp1sco(1:6),comp2sco(1:6),'b')
% scatter(comp1sco(7:12),comp2sco(7:12),'k')
% legend('S6','HI')
% title('PCA')
% xlabel('PC1')
% ylabel('PC2')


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

% HI vs S0
ddsgenesS0 = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\ddsgenesS0.csv');
ddsgenesidS0 = ddsgenesS0(:,1);
ddsgenesmatS0 = table2array(ddsgenesidS0);
diffgeneindS0 = ismember(ddsgenesmatS0,recongeneids);
diffindS0 = find(diffgeneindS0==1); 
RECONddsgenesS0 = ddsgenesS0(diffindS0,:); 
% writetable(RECONddsgenesS0,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS0.csv')

% HI vs S1
ddsgenesS1 = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\ddsgenesS1.csv');
ddsgenesidS1 = ddsgenesS1(:,1);
ddsgenesmatS1 = table2array(ddsgenesidS1);
diffgeneindS1 = ismember(ddsgenesmatS1,recongeneids);
diffindS1 = find(diffgeneindS1==1); 
RECONddsgenesS1 = ddsgenesS1(diffindS1,:); 
% writetable(RECONddsgenesS1,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS1.csv')

% HI vs S2
ddsgenesS2 = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\ddsgenesS2.csv');
ddsgenesidS2 = ddsgenesS2(:,1);
ddsgenesmatS2 = table2array(ddsgenesidS2);
diffgeneindS2 = ismember(ddsgenesmatS2,recongeneids);
diffindS2 = find(diffgeneindS2==1); 
RECONddsgenesS2 = ddsgenesS2(diffindS2,:); 
% writetable(RECONddsgenesS2,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS2.csv')

% HI vs S3
ddsgenesS3 = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\ddsgenesS3.csv');
ddsgenesidS3 = ddsgenesS3(:,1);
ddsgenesmatS3 = table2array(ddsgenesidS3);
diffgeneindS3 = ismember(ddsgenesmatS3,recongeneids);
diffindS3 = find(diffgeneindS3==1); 
RECONddsgenesS3 = ddsgenesS3(diffindS3,:); 
% writetable(RECONddsgenesS3,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS3.csv')

% HI vs S4
ddsgenesS4 = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\ddsgenesS4.csv');
ddsgenesidS4 = ddsgenesS4(:,1);
ddsgenesmatS4 = table2array(ddsgenesidS4);
diffgeneindS4 = ismember(ddsgenesmatS4,recongeneids);
diffindS4 = find(diffgeneindS4==1); 
RECONddsgenesS4 = ddsgenesS4(diffindS4,:); 
% writetable(RECONddsgenesS4,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS4.csv')

% HI vs S5
ddsgenesS5 = readtable('C:\Users\jlkin\OneDrive\Documents\Research\Metabolism Project\ddsgenesS5.csv');
ddsgenesidS5 = ddsgenesS5(:,1);
ddsgenesmatS5 = table2array(ddsgenesidS5);
diffgeneindS5 = ismember(ddsgenesmatS5,recongeneids);
diffindS5 = find(diffgeneindS5==1); 
RECONddsgenesS5 = ddsgenesS2(diffindS5,:); 
% writetable(RECONddsgenesS5,'C:/Users/jlkin/OneDrive/Documents/Research/Metabolism Project/RECONddsgenesS5.csv')
%% Create arrays of up and downregulated genes
% HI vs S6 5x fold change
onreactionsT = RECONddsgenes(table2array(RECONddsgenes(:,3))>5,1);
rhoT = RECONddsgenes(table2array(RECONddsgenes(:,3))>5,3);
Rindon = ismember(recongeneids,table2array(onreactionsT));
onreactions = model0.genes(find(Rindon==1));
lenon = 1:length(onreactions);
[~, iaon, ~] = unique(regexprep(onreactions, '_\S*$', ''));
onind = setdiff(lenon, iaon');
rho = [rhoT(1:onind(1)-1,1);rhoT(onind(1)-1,1);rhoT(onind(1):height(rhoT),1)];
for i=2:length(onind)
    rho = [rho(1:onind(i)-1,1);rho(onind(i),1);rho(onind(i):height(rho),1)];
end
rho = table2array(rho);

% rho = [rhoT(1:12,1);rhoT(12,1);rhoT(13:45,1)];
% rho = [rho(1:21,1);rho(21,1);rho(22:46,1)];
% rho = table2array([rho(1:36,1);rho(36,1);rho(37:47,1)]);

offreactionsT = RECONddsgenes(table2array(RECONddsgenes(:,3))<-5,1);
kappaT = RECONddsgenes(table2array(RECONddsgenes(:,3))<-5,3);
Rindoff = ismember(recongeneids,table2array(offreactionsT));
offreactions = model0.genes(find(Rindoff==1));
lenoff = 1:length(offreactions);
[~, ia, ~] = unique(regexprep(offreactions, '_\S*$', ''));
offind = setdiff(lenoff, ia');
kappa = [kappaT(1:offind-1,1);kappaT(offind-1,1);kappaT(offind:height(kappaT),1)];
kappa = table2array(kappa);
% kappa = [kappaT(1:16,1);kappaT(16,1);kappaT(17:26,1)];
% kappa = table2array(kappa);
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

%% HI vs S0
RECONddsgenesS0 = sortrows(RECONddsgenesS0);
onreactionsTS0 = RECONddsgenesS0(table2array(RECONddsgenesS0(:,3))>0,1);
rhoTS0 = RECONddsgenesS0(table2array(RECONddsgenesS0(:,3))>0,3);
RindonS0 = ismember(recongeneids,table2array(onreactionsTS0));
onreactionsS0 = model0.genes(RindonS0);
sorttab = [onreactionsS0, regexprep(onreactionsS0, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
onreactionsS0 = onreactionsS0(sortind,:);
lenonS0 = 1:length(onreactionsS0);
[~, iaon0, ~] = unique(regexprep(onreactionsS0, '_\S*$', ''));
onindS0 = setdiff(lenonS0, iaon0');
rhoS0 = [rhoTS0(1:onindS0(1)-1,1);rhoTS0(onindS0(1)-1,1);rhoTS0(onindS0(1):height(rhoTS0),1)];
for i=2:length(onindS0)
    rhoS0 = [rhoS0(1:onindS0(i)-1,1);rhoS0(onindS0(i),1);rhoS0(onindS0(i):height(rhoS0),1)];
end
rhoS0 = table2array(rhoS0);

offreactionsTS0 = RECONddsgenesS0(table2array(RECONddsgenesS0(:,3))<-0,1);
kappaTS0 = RECONddsgenesS0(table2array(RECONddsgenesS0(:,3))<-0,3);
RindoffS0 = ismember(recongeneids,table2array(offreactionsTS0));
offreactionsS0 = model0.genes(RindoffS0);
sorttab = [offreactionsS0, regexprep(offreactionsS0, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
offreactionsS0 = offreactionsS0(sortind,:);
lenoffS0 = 1:length(offreactionsS0);
[~, iaoff0, ~] = unique(regexprep(offreactionsS0, '_\S*$', ''));
offindS0 = setdiff(lenoffS0, iaoff0');
kappaS0 = [kappaTS0(1:offindS0(1)-1,1);kappaTS0(offindS0(1)-1,1);kappaTS0(offindS0(1):height(kappaTS0),1)];
for i=2:length(offindS0)
    kappaS0 = [kappaS0(1:offindS0(i)-1,1);kappaS0(offindS0(i),1);kappaS0(offindS0(i):height(kappaS0),1)];
end
kappaS0 = table2array(kappaS0);


%% HI vs S1
RECONddsgenesS1 = sortrows(RECONddsgenesS1);
onreactionsTS1 = RECONddsgenesS1(table2array(RECONddsgenesS1(:,3))>0,1);
rhoTS1 = RECONddsgenesS1(table2array(RECONddsgenesS1(:,3))>0,3);
RindonS1 = ismember(recongeneids,table2array(onreactionsTS1));
onreactionsS1 = model0.genes(RindonS1);
sorttab = [onreactionsS1, regexprep(onreactionsS1, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
onreactionsS1 = onreactionsS1(sortind,:);
lenonS1 = 1:length(onreactionsS1);
[~, iaon1, ~] = unique(regexprep(onreactionsS1, '_\S*$', ''));
onindS1 = setdiff(lenonS1, iaon1');
rhoS1 = [rhoTS1(1:onindS1(1)-1,1);rhoTS1(onindS1(1)-1,1);rhoTS1(onindS1(1):height(rhoTS1),1)];
for i=2:length(onindS1)
    rhoS1 = [rhoS1(1:onindS1(i)-1,1);rhoS1(onindS1(i),1);rhoS1(onindS1(i):height(rhoS1),1)];
end
rhoS1 = table2array(rhoS1);

offreactionsTS1 = RECONddsgenesS1(table2array(RECONddsgenesS1(:,3))<-0,1);
kappaTS1 = RECONddsgenesS1(table2array(RECONddsgenesS1(:,3))<-0,3);
RindoffS1 = ismember(recongeneids,table2array(offreactionsTS1));
offreactionsS1 = model0.genes(RindoffS1);
sorttab = [offreactionsS1, regexprep(offreactionsS1, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
offreactionsS1 = offreactionsS1(sortind,:);
lenoffS1 = 1:length(offreactionsS1);
[~, iaoff1, ~] = unique(regexprep(offreactionsS1, '_\S*$', ''));
offindS1 = setdiff(lenoffS1, iaoff1');
kappaS1 = [kappaTS1(1:offindS1(1)-1,1);kappaTS1(offindS1(1)-1,1);kappaTS1(offindS1(1):height(kappaTS1),1)];
for i=2:length(offindS1)
    kappaS1 = [kappaS1(1:offindS1(i)-1,1);kappaS1(offindS1(i),1);kappaS1(offindS1(i):height(kappaS1),1)];
end
kappaS1 = table2array(kappaS1);

%% HI vs S2
RECONddsgenesS2 = sortrows(RECONddsgenesS2);
onreactionsTS2 = RECONddsgenesS2(table2array(RECONddsgenesS2(:,3))>0,1);
rhoTS2 = RECONddsgenesS2(table2array(RECONddsgenesS2(:,3))>0,3);
RindonS2 = ismember(recongeneids,table2array(onreactionsTS2));
onreactionsS2 = model0.genes(RindonS2);
sorttab = [onreactionsS2, regexprep(onreactionsS2, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
onreactionsS2 = onreactionsS2(sortind,:);
lenonS2 = 1:length(onreactionsS2);
[~, iaon2, ~] = unique(regexprep(onreactionsS2, '_\S*$', ''));
onindS2 = setdiff(lenonS2, iaon2');
rhoS2 = [rhoTS2(1:onindS2(1)-1,1);rhoTS2(onindS2(1)-1,1);rhoTS2(onindS2(1):height(rhoTS2),1)];
for i=2:length(onindS2)
    rhoS2 = [rhoS2(1:onindS2(i)-1,1);rhoS2(onindS2(i),1);rhoS2(onindS2(i):height(rhoS2),1)];
end
rhoS2 = table2array(rhoS2);

offreactionsTS2 = RECONddsgenesS2(table2array(RECONddsgenesS2(:,3))<-0,1);
kappaTS2 = RECONddsgenesS2(table2array(RECONddsgenesS2(:,3))<-0,3);
RindoffS2 = ismember(recongeneids,table2array(offreactionsTS2));
offreactionsS2 = model0.genes(RindoffS2);
sorttab = [offreactionsS2, regexprep(offreactionsS2, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
offreactionsS2 = offreactionsS2(sortind,:);
lenoffS2 = 1:length(offreactionsS2);
[~, iaoff2, ~] = unique(regexprep(offreactionsS2, '_\S*$', ''));
offindS2 = setdiff(lenoffS2, iaoff2');
kappaS2 = [kappaTS2(1:offindS2(1)-1,1);kappaTS2(offindS2(1)-1,1);kappaTS2(offindS2(1):height(kappaTS2),1)];
for i=2:length(offindS2)
    kappaS2 = [kappaS2(1:offindS2(i)-1,1);kappaS2(offindS2(i),1);kappaS2(offindS2(i):height(kappaS2),1)];
end
kappaS2 = table2array(kappaS2);

%% HI vs S3
RECONddsgenesS3 = sortrows(RECONddsgenesS3);
onreactionsTS3 = RECONddsgenesS3(table2array(RECONddsgenesS3(:,3))>0,1);
rhoTS3 = RECONddsgenesS3(table2array(RECONddsgenesS3(:,3))>0,3);
RindonS3 = ismember(recongeneids,table2array(onreactionsTS3));
onreactionsS3 = model0.genes(RindonS3);
sorttab = [onreactionsS3, regexprep(onreactionsS3, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
onreactionsS3 = onreactionsS3(sortind,:);
lenonS3 = 1:length(onreactionsS3);
[~, iaon3, ~] = unique(regexprep(onreactionsS3, '_\S*$', ''));
onindS3 = setdiff(lenonS3, iaon3');
rhoS3 = [rhoTS3(1:onindS3(1)-1,1);rhoTS3(onindS3(1)-1,1);rhoTS3(onindS3(1):height(rhoTS3),1)];
for i=2:length(onindS3)
    rhoS3 = [rhoS3(1:onindS3(i)-1,1);rhoS3(onindS3(i),1);rhoS3(onindS3(i):height(rhoS3),1)];
end
rhoS3 = table2array(rhoS3);

offreactionsTS3 = RECONddsgenesS3(table2array(RECONddsgenesS3(:,3))<-0,1);
kappaTS3 = RECONddsgenesS3(table2array(RECONddsgenesS3(:,3))<-0,3);
RindoffS3 = ismember(recongeneids,table2array(offreactionsTS3));
offreactionsS3 = model0.genes(RindoffS3);
sorttab = [offreactionsS3, regexprep(offreactionsS3, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
offreactionsS3 = offreactionsS3(sortind,:);
lenoffS3 = 1:length(offreactionsS3);
[~, iaoff3, ~] = unique(regexprep(offreactionsS3, '_\S*$', ''));
offindS3 = setdiff(lenoffS3, iaoff3');
kappaS3 = [kappaTS3(1:offindS3(1)-1,1);kappaTS3(offindS3(1)-1,1);kappaTS3(offindS3(1):height(kappaTS3),1)];
for i=2:length(offindS3)
    kappaS3 = [kappaS3(1:offindS3(i)-1,1);kappaS3(offindS3(i),1);kappaS3(offindS3(i):height(kappaS3),1)];
end
kappaS3 = table2array(kappaS3);

%% HI vs S4
RECONddsgenesS4 = sortrows(RECONddsgenesS4);
onreactionsTS4 = RECONddsgenesS4(table2array(RECONddsgenesS4(:,3))>0,1);
rhoTS4 = RECONddsgenesS4(table2array(RECONddsgenesS4(:,3))>0,3);
RindonS4 = ismember(recongeneids,table2array(onreactionsTS4));
onreactionsS4 = model0.genes(RindonS4);
sorttab = [onreactionsS4, regexprep(onreactionsS4, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
onreactionsS4 = onreactionsS4(sortind,:);
lenonS4 = 1:length(onreactionsS4);
[~, iaon4, ~] = unique(regexprep(onreactionsS4, '_\S*$', ''));
onindS4 = setdiff(lenonS4, iaon4');
rhoS4 = [rhoTS4(1:onindS4(1)-1,1);rhoTS4(onindS4(1)-1,1);rhoTS4(onindS4(1):height(rhoTS4),1)];
for i=2:length(onindS4)
    rhoS4 = [rhoS4(1:onindS4(i)-1,1);rhoS4(onindS4(i),1);rhoS4(onindS4(i):height(rhoS4),1)];
end
rhoS4 = table2array(rhoS4);

offreactionsTS4 = RECONddsgenesS4(table2array(RECONddsgenesS4(:,3))<-0,1);
kappaTS4 = RECONddsgenesS4(table2array(RECONddsgenesS4(:,3))<-0,3);
RindoffS4 = ismember(recongeneids,table2array(offreactionsTS4));
offreactionsS4 = model0.genes(RindoffS4);
sorttab = [offreactionsS4, regexprep(offreactionsS4, '_\S*$', '')];
sorttab2 = sorttab(:,2);
sorttab2 = str2double(sorttab2);
[~, sortind] = sortrows(sorttab2);
offreactionsS4 = offreactionsS4(sortind,:);
lenoffS4 = 1:length(offreactionsS4);
[~, iaoff4, ~] = unique(regexprep(offreactionsS4, '_\S*$', ''));
offindS4 = setdiff(lenoffS4, iaoff4');
kappaS4 = [kappaTS4(1:offindS4(1)-1,1);kappaTS4(offindS4(1)-1,1);kappaTS4(offindS4(1):height(kappaTS4),1)];
for i=2:length(offindS4)
    kappaS4 = [kappaS4(1:offindS4(i)-1,1);kappaS4(offindS4(i),1);kappaS4(offindS4(i):height(kappaS4),1)];
end
kappaS4 = table2array(kappaS4);

%% HI vs S5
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
    kappaS5 = [kappaS5(1:offindS5(i)-1,1);kappaS5(offindS5(i),1);kappaS5(offindS5(i):height(kappaS5),1)];
end
kappaS5 = table2array(kappaS5);
%% Bar charts showing gene fold changes

% x = RECONddsgenes{:,"Var1"};
% y = RECONddsgenes{:,"log2FoldChange"};
% barh(y)
% ylabel('')
% xlabel('log2 Fold Change of all significantly differentially expressed genes')

% y50 = RECONddsgenes{1:50,"log2FoldChange"};
% barh(y50)
% ylabel('')
% xlabel('log2 Fold Change of top 50 significantly differentially expressed genes')

%Set reaction weights
% rho = 1; %Recommended by documentation
% rho = RECONddsgenes(Var1==regexprep(onreactions, '_\S*$', ''),3);
% kappa = 1E-3;

% [flux6, growth6, objective6] = constrain_flux_regulation(model0,... 
%     onreactions, offreactions, kappa, rho);
%% Set reaction bounds
model0 = changeRxnBounds(model0,'GLCt1',-20,'l');
model0 = changeRxnBounds(model0,'GLCt1',0,'u');
model0 = changeRxnBounds(model0,'EX_ala__L_e',-10.03,'l');
model0 = changeRxnBounds(model0,'EX_gly_e',-10.03,'l');


%% Obtain fluxes for each stage
minfluxflag = 1;
%S6 5x
%[fluxr16, growthr16, objectiver16] = constrain_flux_regulation(model0,... 
%    onreactions, offreactions, kappa, rho);

%S6 all
[fluxr16a, growthr16a, objectiver16a] = constrain_flux_regulation(model0,... 
    onreactionsS6, offreactionsS6, kappaS6, rhoS6, [],[],minfluxflag);

%S0
[fluxr10, growthr10, objectiver10] = constrain_flux_regulation(model0,... 
    onreactionsS0, offreactionsS0, kappaS0, rhoS0, [],[],minfluxflag);

%S1
[fluxr11, growthr11, objectiver11] = constrain_flux_regulation(model0,... 
    onreactionsS1, offreactionsS1, kappaS1, rhoS1, [],[],minfluxflag);

%S2
[fluxr12, growthr12, objectiver12] = constrain_flux_regulation(model0,... 
    onreactionsS2, offreactionsS2, kappaS2, rhoS2, [],[],minfluxflag);

%S3
[fluxr13, growthr13, objectiver13] = constrain_flux_regulation(model0,... 
    onreactionsS3, offreactionsS3, kappaS3, rhoS3, [],[],minfluxflag);

%S4
[fluxr14, growthr14, objectiver14] = constrain_flux_regulation(model0,... 
    onreactionsS4, offreactionsS4, kappaS4, rhoS4, [],[],minfluxflag);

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

%% GLP1R perturbations for S6 (Exendin4 treatment target)
onreactionsS6GLPon = onreactionsS6;
rhoS6GLPon = rhoS6;

%% KI of off reactions for S6

for i=1:length(offreactionsS6)
    offKI6 = offreactionsS6;
    offKI6(i) = [];
    kappaKI6 = kappaS6;
    kappaKI6(i) = 1E-3;

    flux6KI = zeros(3741,length(offreactionsS6));
    growth6KI = zeros(3741,length(offreactionsS6));
    objective6KI = zeros(3741,length(offreactionsS6));
    [flux6KI(:,i), growth6KI(:,i), objective6KI(:,i)] = constrain_flux_regulation(model0,... 
    onreactionsS6, offKI6, kappaKI6, rhoS6, [],[],minfluxflag);
end

for i=1:length(offreactionsS6)
    KOind = find(flux6KI(:,i)==fluxr16a);
end

%% KI of S6 5x off reactions

for i=1:length(offreactions)
    offKI65 = offreactions;
    offKI65(i) = [];
    kappaKI65 = kappa;
    kappaKI65(i) = 1E-3;

    flux6KI5 = zeros(3741,length(offreactions));
    growth6KI5 = zeros(3741,length(offreactions));
    objective6KI5 = zeros(3741,length(offreactions));
    [flux6KI5(:,i), growth6KI5(:,i), objective6KI5(:,i)] = constrain_flux_regulation(model0,... 
    onreactions, offKI65, kappaKI65, rho, [],[],minfluxflag);
end


%% KO screen
allgenes = model0.genes;

for i = 1:length(allgenes)
    modelKO = model0;
    modelKO = deleteModelGenes(model0,allgenes(i));

    flux6KO = zeros(3741,length(allgenes));
    growth6KO = zeros(3741,length(allgenes));
    objective6KO = zeros(3741,length(allgenes));

    [flux6KO(:,i), growth6KO(:,i), objective6KO(:,i)] = constrain_flux_regulation(modelKO,... 
    onreactionsS6, offreactionsS6, kappaS6, rhoS6, [],[],minfluxflag);
end

%% Create table of all reactions with flux rates per stage
fluxtab = table(fluxr10, fluxr11, fluxr12, fluxr13,fluxr14, fluxr15,...
    fluxr16a, fluxr1hi);

fluxtab6 = table(fluxr16a, fluxr1hi);

fluxtab.Properties.VariableNames = ["S0","S1","S2","S3","S4","S5","S6","HI"];
fluxtab6.Properties.VariableNames = ["S6","HI"];


%% PCA on flux values
fluxtab = table2array(fluxtab);
[fluxcoeff, fluxscores] = pca(fluxtab);
comp1scores = fluxcoeff(:,1);
comp2scores = fluxcoeff(:,2); 

fluxtab6 = table2array(fluxtab6);
[fluxcoeff6, fluxscores6] = pca(fluxtab6);
comp1scores6 = fluxcoeff6(:,1);
comp2scores6 = fluxcoeff6(:,2);

figure(1)
hold on
scatter(comp1scores(1),comp2scores(1),[16 13 19 20 17],'filled')
scatter(comp1scores(2),comp2scores(2),'y','filled')
scatter(comp1scores(3),comp2scores(3),'g','filled')
scatter(comp1scores(4),comp2scores(4),'r','filled')
scatter(comp1scores(5),comp2scores(5),'m','filled')
scatter(comp1scores(6),comp2scores(6),'c','filled')
scatter(comp1scores(7),comp2scores(7),'b','filled')
scatter(comp1scores(8),comp2scores(8),'k','filled')
legend('S0','S1','S2','S3','S4','S5','S6','HI')
title('PCA')
xlabel('PC1')
ylabel('PC2')

figure(2)
hold on
scatter(comp1scores(6),comp2scores(6),'c','filled')
scatter(comp1scores(7),comp2scores(7),'b','filled')
scatter(comp1scores(8),comp2scores(8),'k','filled')
legend('S5','S6','HI')
title('PCA')
xlabel('PC1')
ylabel('PC2')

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

% clims = [-1 1];
% imagesc(table2array(fluxrxns6(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns6_5(:,2)),clims)
% colorbar
% imagesc(table2array(fluxrxns6_1(:,2)),clims)
% colorbar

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


