%% Metabolic modeling of Stage 6 vehicle and WY treated with log2FC paired rxns

% THIS VERSION IS CURRENTLY USED TO MODEL WY TREATMENT

% Last updated on 20260120 by Matt Tan (MLT)
% Corrected PCA plot - now uses correct orientation and plots scores
% instead of loading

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
addpath(genpath(selpath)) %add the directory and subfolders to path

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
zerogeneids = readtable('DEGS/zerogenes.csv'); %This is important, should be a list of zero expressed genes incorporating ALL YOUR DEG CONDITIONS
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
ddsgenesWY = readtable('DEGS/ddsgenes_hI_WY_v2.csv');
ddsgenesidWY = ddsgenesWY(:,1);
ddsgenesmatWY = table2array(ddsgenesidWY);
diffgeneindWY = ismember(ddsgenesmatWY,recongeneids);
diffindWY = find(diffgeneindWY==1); 
RECONddsgenesWY = ddsgenesWY(diffindWY,:); 


% HI vs Vehicle
ddsgenesVY = readtable('DEGS/ddsgenes_hI_vehicle_v2.csv');
ddsgenesidVY = ddsgenesVY(:,1);
ddsgenesmatVY = table2array(ddsgenesidVY);
diffgeneindVY = ismember(ddsgenesmatVY,recongeneids);
diffindVY = find(diffgeneindVY==1); 
RECONddsgenesVeh = ddsgenesVY(diffindVY,:); 



%% Generate list of up and downregulated genes for each pairing
% Uses a helper function and associated each gene with it's Log2FC. Make
% sure to specify your log2FC threshold (last argument in the function)

log2FC_t = 1;

%S6WY vs HI
[offreactionsS6_WY, kappaS6_WY] = process_downregulated_genes(RECONddsgenesWY, recongeneids, model0, log2FC_t);
[onreactionsS6_WY, rhoS6_WY] = process_upregulated_genes(RECONddsgenesWY, recongeneids, model0, log2FC_t);

%S6Veh vs HI
[offreactionsS6_Veh, kappaS6_Veh] = process_downregulated_genes(RECONddsgenesVeh, recongeneids, model0, log2FC_t);
[onreactionsS6_Veh, rhoS6_Veh] = process_upregulated_genes(RECONddsgenesVeh, recongeneids, model0, log2FC_t);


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
rho_uni = 1;
kappa_uni = 0.001;


%S6 WY treated
[fluxr16WY, growthr16WY, objectiver16WY, inconsistenciesWY, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6_WY_r, offreactionsS6_WY_r, kappa_uni, rho_uni, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better

%S6 Vehicle treated
[fluxr16Veh, growthr16Veh, objectiver16Veh, inconsistencies6Veh, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6_Veh_r, offreactionsS6_Veh_r, kappa_uni, rho_uni, [],[],[], minfluxflag); 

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
%% Filter out reactions with no activity (all zeros or all same value)
% Convert to array for easier manipulation
fluxtab_array = table2array(fluxtab);

% Option 1: Remove rows where ALL values are zero
active_reactions = any(fluxtab_array ~= 0, 2);
fluxtab_filtered = fluxtab(active_reactions, :);

% Display how many reactions were filtered out
fprintf('Reactions filtered from fluxtab: %d out of %d\n', sum(~active_reactions), height(fluxtab));

%% PCA on flux values

% All stages comparison
fluxtab_2 = table2array(fluxtab_filtered)';
[fluxcoeff, fluxscores, ~, ~, explained] = pca(fluxtab_2);
comp1scores = fluxscores(:,1);
comp2scores = fluxscores(:,2); 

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


%% Analyze reaction contributions to PC space movement

% Extract coordinates in 2D PC space
% comp1scores = PC1 coordinates [WY; Vehicle; HI]
% comp2scores = PC2 coordinates [WY; Vehicle; HI]

flux_threshold = 0.0005; % Try to filter out zero or near zero fluxes
flux_change_threshold = 0.005; % We also want to filter for reactions with an actual change in flux

% Create 2D vectors in PC space [PC1; PC2]
vec_veh_to_hi = [comp1scores(3) - comp1scores(2); 
                 comp2scores(3) - comp2scores(2)];  % Vehicle → HI
                 
vec_wy_to_hi = [comp1scores(3) - comp1scores(1); 
                comp2scores(3) - comp2scores(1)];   % WY → HI
                
vec_veh_to_wy = [comp1scores(1) - comp1scores(2); 
                 comp2scores(1) - comp2scores(2)];  % Vehicle → WY (treatment effect)


% Calculate flux differences (in reaction space)
flux_diff_WY_Veh = fluxr16WY - fluxr16Veh;  % Effect of WY treatment
flux_diff_Veh_HI = fluxr1hi - fluxr16Veh;   % Gap between Vehicle and HI
flux_diff_WY_HI = fluxr1hi - fluxr16WY;     % Gap between WY and HI


% Project flux differences onto PC space
% Weight flux differences by PC loadings (fluxscores)
% This tells us how much each reaction's flux change contributes to PC movement
pc1_contribution = flux_diff_WY_Veh .* fluxscores(:,1);
pc2_contribution = flux_diff_WY_Veh .* fluxscores(:,2);

% Combined contribution (Euclidean distance in PC1-PC2 space)
combined_contribution = sqrt(pc1_contribution.^2 + pc2_contribution.^2);


% Create results table
contribution_table = table(model0.rxns, model0.rxnNames, ...
    flux_diff_WY_Veh, pc1_contribution, pc2_contribution, combined_contribution, ...
    fluxr16WY, fluxr16Veh, ...
    'VariableNames', {'Reaction_ID', 'Reaction_Name', 'Flux_Change', ...
    'PC1_Contribution', 'PC2_Contribution', 'Combined_Contribution', ...
    'WY_Flux', 'Vehicle_Flux'});


% Sort by absolute combined contribution
contribution_table.Abs_Combined = abs(contribution_table.Combined_Contribution);
contribution_table = sortrows(contribution_table, 'Abs_Combined', 'descend');

% Display top contributors
fprintf('\n=== Top 20 Reactions Contributing to WY Effect in PC Space ===\n');
disp(contribution_table(1:20, [1:4, 6]));

% Save full results
%writetable(contribution_table, 'PC_contribution_analysis.csv');

%% Aggregate contributions by subsystem

% Get subsystems for each reaction
subsystems = model0.subSystems;

% Flatten nested cell arrays and handle empty entries
subsystems_flat = cell(length(subsystems), 1);
for i = 1:length(subsystems)
    if isempty(subsystems{i})
        subsystems_flat{i} = 'Unknown';
    elseif iscell(subsystems{i})
        % If it's a cell array, take the first entry
        if isempty(subsystems{i}{1})
            subsystems_flat{i} = 'Unknown';
        else
            subsystems_flat{i} = subsystems{i}{1};
        end
    else
        % If it's already a string
        subsystems_flat{i} = subsystems{i};
    end
end

% Now get unique subsystems
unique_subsystems = unique(subsystems_flat);
n_subsystems = length(unique_subsystems);

% Initialize subsystem aggregation
subsystem_contributions = zeros(n_subsystems, 4);

for i = 1:n_subsystems
    subsys = unique_subsystems{i};
    
    % Find reactions in this subsystem
    subsys_idx = strcmp(subsystems_flat, subsys);
    
    % Aggregate contributions
    subsystem_contributions(i, 1) = sum(abs(pc1_contribution(subsys_idx)));
    subsystem_contributions(i, 2) = sum(abs(pc2_contribution(subsys_idx)));
    subsystem_contributions(i, 3) = sum(abs(combined_contribution(subsys_idx)));
    subsystem_contributions(i, 4) = sum(subsys_idx);  % Number of reactions
end

% Create subsystem table
subsystem_table = table(unique_subsystems, ...
    subsystem_contributions(:,1), subsystem_contributions(:,2), ...
    subsystem_contributions(:,3), subsystem_contributions(:,4), ...
    'VariableNames', {'Subsystem', 'PC1_Contribution', 'PC2_Contribution', ...
    'Total_Contribution', 'N_Reactions'});

% Remove 'Unknown' if you want to filter it out
% subsystem_table = subsystem_table(~strcmp(subsystem_table.Subsystem, 'Unknown'), :);

subsystem_table = sortrows(subsystem_table, 'Total_Contribution', 'descend');

fprintf('\n=== Top Subsystems Contributing to WY Effect ===\n');
disp(subsystem_table(1:min(15, height(subsystem_table)), :));



%writetable(subsystem_table, 'subsystem_contribution_analysis.csv');

%% Directional Analysis for reactions

% First, ensure we have the flux difference column
if ~ismember('Flux_Change', contribution_table.Properties.VariableNames)
    flux_diff_WY_Veh = fluxr16WY - fluxr16Veh;
    contribution_table.Flux_Change = flux_diff_WY_Veh;
end

% Extract PC coordinates for each condition
% fluxcoeff contains PC loadings - rows are samples [WY, Vehicle, HI]
pc1_WY = fluxcoeff(1, 1);
pc2_WY = fluxcoeff(1, 2);

pc1_Veh = fluxcoeff(2, 1);
pc2_Veh = fluxcoeff(2, 2);

pc1_HI = fluxcoeff(3, 1);
pc2_HI = fluxcoeff(3, 2);

% Calculate directional vectors
vec_veh_to_hi = [pc1_HI - pc1_Veh; pc2_HI - pc2_Veh];
ideal_direction = vec_veh_to_hi / norm(vec_veh_to_hi);

vec_veh_to_wy = [pc1_WY - pc1_Veh; pc2_WY - pc2_Veh];
wy_effect = vec_veh_to_wy / norm(vec_veh_to_wy);  

vec_wy_to_hi = [pc1_HI - pc1_WY; pc2_HI - pc2_WY];
distance_veh_to_hi = norm(vec_veh_to_hi);
distance_wy_to_hi = norm(vec_wy_to_hi);
improvement = (distance_veh_to_hi - distance_wy_to_hi) / distance_veh_to_hi * 100;

% Overall alignment
alignment = dot(wy_effect, ideal_direction);

fprintf('\n========================================\n');
fprintf('DIRECTIONAL ANALYSIS\n');
fprintf('========================================\n\n');
fprintf('Vehicle to HI distance: %.4f\n', distance_veh_to_hi);
fprintf('WY to HI distance: %.4f\n', distance_wy_to_hi);
fprintf('Improvement: %.2f%%\n', improvement);
fprintf('WY treatment alignment with Vehicle->HI direction: %.3f\n', alignment);
fprintf('(1.0 = perfect alignment, 0 = perpendicular, -1 = opposite)\n\n');

% Calculate alignment score for each reaction
% Ensure Alignment_Score column exists
if ~ismember('Alignment_Score', contribution_table.Properties.VariableNames)
    contribution_table.Alignment_Score = zeros(height(contribution_table), 1);
end

% Calculate NORMALIZED alignment for each reaction
for i = 1:height(contribution_table)
    rxn_effect = [pc1_contribution(i); pc2_contribution(i)];
    rxn_magnitude = norm(rxn_effect);
    
    if rxn_magnitude > 1E-6 % Avoid division by zero
        rxn_direction = rxn_effect / rxn_magnitude;  % Normalize to unit vector
        contribution_table.Alignment_Score(i) = dot(rxn_direction, ideal_direction);
    else
        contribution_table.Alignment_Score(i) = 0;  % No contribution = no alignment
    end
end

% Calculate Smart Score (magnitude weighted by positive alignment)
contribution_table.Smart_Score = contribution_table.Combined_Contribution .* ...
                                  max(contribution_table.Alignment_Score, 0);

% Alternative weighted score
contribution_table.Weighted_Score = contribution_table.Combined_Contribution .* ...
                                     (contribution_table.Alignment_Score + 1) / 2;

fprintf('=== Columns now in contribution_table ===\n');
disp(contribution_table.Properties.VariableNames');

% Sort and display by different metrics
fprintf('\n=== Top 20 by Combined Contribution (Magnitude) ===\n');
contribution_table_by_mag = sortrows(contribution_table, 'Combined_Contribution', 'descend');
disp(contribution_table_by_mag(1:min(20, height(contribution_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'WY_Flux', 'Vehicle_Flux', 'Flux_Change', 'Combined_Contribution', 'Alignment_Score'}));

fprintf('\n=== Top 20 by Alignment Score (Direction) ===\n');
contribution_table_by_align = sortrows(contribution_table, 'Alignment_Score', 'descend');
disp(contribution_table_by_align(1:min(20, height(contribution_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'WY_Flux', 'Vehicle_Flux', 'Flux_Change', 'Combined_Contribution', 'Alignment_Score'}));

fprintf('\n=== Top 20 by Smart Score (Magnitude + Direction) ===\n');
contribution_table_by_smart = sortrows(contribution_table, 'Smart_Score', 'descend');
disp(contribution_table_by_smart(1:min(20, height(contribution_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'WY_Flux', 'Vehicle_Flux', 'Flux_Change', 'Combined_Contribution', 'Alignment_Score', 'Smart_Score'}));

% Save all versions
%writetable(contribution_table_by_mag, 'reactions_by_magnitude.csv');
%writetable(contribution_table_by_align, 'reactions_by_alignment.csv');
%writetable(contribution_table_by_smart, 'reactions_by_smart_score.csv');

%% Compare Rankings

top_n = 20;

top_by_mag = contribution_table_by_mag.Reaction_ID(1:min(top_n, height(contribution_table)));
top_by_align = contribution_table_by_align.Reaction_ID(1:min(top_n, height(contribution_table)));
top_by_smart = contribution_table_by_smart.Reaction_ID(1:min(top_n, height(contribution_table)));

% Find overlaps
overlap_mag_align = intersect(top_by_mag, top_by_align);
overlap_mag_smart = intersect(top_by_mag, top_by_smart);
overlap_align_smart = intersect(top_by_align, top_by_smart);
overlap_all_three = intersect(overlap_mag_align, top_by_smart);

fprintf('\n========================================\n');
fprintf('COMPARISON OF TOP 20 REACTIONS\n');
fprintf('========================================\n\n');
fprintf('Overlap Magnitude & Alignment: %d reactions\n', length(overlap_mag_align));
fprintf('Overlap Magnitude & Smart Score: %d reactions\n', length(overlap_mag_smart));
fprintf('Overlap Alignment & Smart Score: %d reactions\n', length(overlap_align_smart));
fprintf('In ALL THREE top-20 lists: %d reactions\n\n', length(overlap_all_three));

if ~isempty(overlap_all_three)
    fprintf('=== HIGH CONFIDENCE REACTIONS (in all three top-20 lists) ===\n\n');
    for i = 1:length(overlap_all_three)
        rxn_idx = find(strcmp(contribution_table.Reaction_ID, overlap_all_three{i}), 1);
        if ~isempty(rxn_idx)
            fprintf('%d. %s: %s\n', i, overlap_all_three{i}, ...
                contribution_table.Reaction_Name{rxn_idx});
            fprintf('   Magnitude: %.4f | Alignment: %.4f | Smart: %.4f\n\n', ...
                contribution_table.Combined_Contribution(rxn_idx), ...
                contribution_table.Alignment_Score(rxn_idx), ...
                contribution_table.Smart_Score(rxn_idx));
        end
    end
end



