%% Reaction-level Flux Analysis and Visualization
% Compare individual reactions between SC-islet differentiation stages

%% Step 1: Extract reaction information and organize flux data

fprintf('Total reactions in model: %d\n', length(model0.rxns));

% Initialize storage for reaction fluxes
reaction_flux = struct();
stages = {'S0', 'S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'HI'};
flux_arrays = {fluxr10, fluxr11, fluxr12, fluxr13, fluxr14, fluxr15, fluxr16a, fluxr1hi};

% Store flux values for each stage
for stage_idx = 1:length(stages)
    stage = stages{stage_idx};
    reaction_flux.(stage) = flux_arrays{stage_idx};
end

% Create table with reaction names and fluxes
reaction_table = array2table([reaction_flux.S0, reaction_flux.S1, reaction_flux.S2, reaction_flux.S3, ...
    reaction_flux.S4, reaction_flux.S5, reaction_flux.S6, reaction_flux.HI], ...
                             'VariableNames', stages, ...
                             'RowNames', model0.rxns);

fprintf('Reaction flux table created\n');

%% Step 2: Filter for active reactions (remove zero/near-zero activity)

% Calculate max absolute flux across all stages for each reaction
max_flux_per_reaction = max(abs(reaction_table{:,:}), [], 2);

% Keep reactions with meaningful activity (threshold: 0.0005 mmol/gDW/hr)
activity_threshold = 0.0005;
active_reactions_mask = max_flux_per_reaction > activity_threshold;
active_reactions = model0.rxns(active_reactions_mask);
reaction_table_active = reaction_table(active_reactions_mask, :);

fprintf('Active reactions (|flux| > %.5f): %d/%d\n', ...
        activity_threshold, sum(active_reactions_mask), length(model0.rxns));

%% Step 3: Get subsystem annotations for active reactions
% This helps with interpretation later
active_rxn_subsystems = model0.subSystems(active_reactions_mask);
active_rxn_names = model0.rxnNames(active_reactions_mask);

%% Step 4: Compare S6 and HI reactions specifically

% Calculate fold changes and differences Veh and WY
s6_hi_ratio = reaction_table_active.S6 ./ (reaction_table_active.HI + 1e-9);
s6_hi_log2FC = log2((abs(reaction_table_active.S6) + 1e-6) ./ (abs(reaction_table_active.HI) + 1e-6));
s6_hi_diff = reaction_table_active.S6 - reaction_table_active.HI;

% Calculate different scaling metrics
% 1. Absolute difference (raw change)
abs_diff = abs(s6_hi_diff);

% 2. Normalized difference (difference per reaction/maximum abs diff in set
norm_diff = s6_hi_diff / max(abs_diff);
abs_norm_diff = abs(norm_diff);

% 3. Percent change relative to the maximum flux in either condition
max_flux = max(abs(reaction_table_active.S6), abs(reaction_table_active.HI));
percent_change = 100 * abs(s6_hi_diff) ./ (max_flux + 1e-9);

% 4. Z-score (how many standard deviations from the mean difference)
mean_diff = mean(abs(s6_hi_diff));
std_diff = std(abs(s6_hi_diff));
z_score = (abs(s6_hi_diff) - mean_diff) / std_diff;

% 5. Scaled difference (difference divided by mean flux across both conditions)
mean_flux_both = (abs(reaction_table_active.S6) + abs(reaction_table_active.HI)) / 2;
scaled_diff = abs(s6_hi_diff) ./ (mean_flux_both + 1e-6);

% Create comparison table
S6_HI_comparison = table(active_reactions, ...
                        active_rxn_names, ...
                        active_rxn_subsystems, ...
                        reaction_table_active.S6, ...
                        reaction_table_active.HI, ...
                        s6_hi_diff, ...
                        s6_hi_ratio, ...
                        s6_hi_log2FC, ...
                        abs_diff, ...
                        norm_diff, ...
                        abs_norm_diff, ...
                        percent_change, ...
                        z_score, ...
                        scaled_diff, ...
                        'VariableNames', {'Reaction_ID', 'Reaction_Name', 'Subsystem', ...
                                         'S6_Flux', 'HI_Flux', 'Difference', 'Ratio', 'Log2FC', ...
                                         'Abs_Difference', 'Normalized_Difference', 'Abs_Normalized_Difference', ...
                                         'Percent_Change', 'Z_Score', 'Scaled_Difference'}); %These are your options for sorting

% Indicate sort method here (default is absolute normalized difference)
sort_metric = 'Abs_Normalized_Difference' % options are listed above

% Sort based on chosen metrix
S6_HI_comparison = sortrows(S6_HI_comparison, sort_metric, 'descend');

fprintf('\n=== Top 25 Most Different Reactions: S6 vs HI ===\n');
fprintf('Sorted by: %s\n', sort_metric);
disp(S6_HI_comparison(1:min(25, height(S6_HI_comparison)), {'Reaction_ID', 'Reaction_Name', 'Subsystem', 'S6_Flux', 'HI_Flux', 'Difference', 'Normalized_Difference', sort_metric}));

% Save comparison
writetable(S6_HI_comparison, 'output/S6_vs_HI_reaction_comparison_recon1_biomass.csv');

%% Step 5a: Identify reactions with largest directional differences WY vs Vehicle (sign-aware)

S6_flux = S6_HI_comparison.S6_Flux;
HI_flux = S6_HI_comparison.HI_Flux;

% WY "greater" in direction:
S6_greater_mask = (abs(S6_flux) > abs(HI_flux));

% WY "less" in direction:
S6_less_mask = (abs(S6_flux) < abs(HI_flux));

% Get tables for each
S6_greater_table = S6_HI_comparison(S6_greater_mask, :);
S6_greater_table = sortrows(S6_greater_table, sort_metric, 'descend');

S6_less_table = S6_HI_comparison(S6_less_mask, :);
S6_less_table = sortrows(S6_less_table, sort_metric, 'descend');

fprintf('\n=== Top 25 Reactions: S6 Flux Greater Than HI (by direction/sign) ===\n');
disp(S6_greater_table(1:min(25, height(S6_greater_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'Subsystem', 'S6_Flux', 'HI_Flux', 'Difference', 'Normalized_Difference', sort_metric}));

fprintf('\n=== Top 25 Reactions: S6 Flux Less Than HI (by direction/sign) ===\n');
disp(S6_less_table(1:min(25, height(S6_less_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'Subsystem', 'S6_Flux', 'HI_Flux', 'Difference', 'Normalized_Difference', sort_metric}));

writetable(S6_greater_table, 'S6_vs_HI_reactions_greater.csv');
writetable(S6_less_table, 'S6_vs_HI_reactions_less.csv');
%% Step 5b: Identify top 25 reactions with direction reversal from S6 to HI

% Logical mask for direction reversal
flux_direction_reversal_mask = ...
    ((S6_flux > 0) & (HI_flux < 0)) | ((S6_flux < 0) & (HI_flux > 0));

reversal_table = S6_HI_comparison(flux_direction_reversal_mask, :);
reversal_table = sortrows(reversal_table, sort_metric, 'descend');

fprintf('\n=== Top 25 Reactions: Direction Reversal (S6 vs HI) ===\n');
fprintf('Total reactions flipped: %d\n', height(reversal_table));
disp(reversal_table(1:min(25, height(reversal_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'S6_Flux', 'HI_Flux', 'Difference', 'Normalized_Difference', sort_metric}));
%% Step 5c: Flag reactions switching between zero and nonzero

nearzero_threshold = 0.0005; % you can adjust this as needed

S6_is_zero = abs(S6_flux) < nearzero_threshold;
HI_is_zero = abs(HI_flux) < nearzero_threshold;

% Find reactions switching from zero (HI) to nonzero (S6)
zero_to_nonzero_mask = HI_is_zero & ~S6_is_zero;

% Find reactions switching from nonzero (HI) to zero (S6)
nonzero_to_zero_mask = ~HI_is_zero & S6_is_zero;

% Combine for a bidirectional switch mask (optional)
switch_either_mask = zero_to_nonzero_mask | nonzero_to_zero_mask;

% Create tables and sort
zero_to_nonzero_table = S6_HI_comparison(zero_to_nonzero_mask, :);
zero_to_nonzero_table = sortrows(zero_to_nonzero_table, sort_metric, 'descend');

nonzero_to_zero_table = S6_HI_comparison(nonzero_to_zero_mask, :);
nonzero_to_zero_table = sortrows(nonzero_to_zero_table, sort_metric, 'descend');

switch_either_table = S6_HI_comparison(switch_either_mask, :);
switch_either_table = sortrows(switch_either_table, sort_metric, 'descend');

fprintf('\n=== Top 25 Reactions switched from zero (HI) to nonzero (S6) ===\n');
fprintf('Total reactions switched "on": %d\n', height(zero_to_nonzero_table));
disp(zero_to_nonzero_table(1:min(25, height(zero_to_nonzero_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'S6_Flux', 'HI_Flux', 'Difference', 'Normalized_Difference', sort_metric}));

fprintf('\n=== Top 25 Reactions switched from nonzero (HI) to zero (S6) ===\n');
fprintf('Total reactions switched "off": %d\n', height(nonzero_to_zero_table));
disp(nonzero_to_zero_table(1:min(25, height(nonzero_to_zero_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'S6_Flux', 'HI_Flux', 'Difference', 'Normalized_Difference', sort_metric}));
    
fprintf('\n=== Top 25 Reactions switched between zero and nonzero (either direction) ===\n');
disp(switch_either_table(1:min(25, height(switch_either_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'S6_Flux', 'HI_Flux', 'Difference', 'Normalized_Difference', sort_metric}));

% Optionally save
%writetable(zero_to_nonzero_table, 'S6_vs_HI_zero_to_nonzero.csv');
%writetable(nonzero_to_zero_table, 'S6_vs_HI_nonzero_to_zero.csv');
%writetable(switch_either_table, 'S6_vs_HI_zero_nonzero_switch_either.csv');

%% Step 6: Bar plot of top differential reactions

% Get top 30 most different reactions
top_n = min(30, length(active_reactions));
top_reactions = s6_hi_comparison.Reaction_ID(1:top_n);
top_rxn_names = s6_hi_comparison.Reaction_Name(1:top_n);

% Extract data for these reactions
top_rxn_data = [s6_hi_comparison.S6_Flux(1:top_n), ...
                s6_hi_comparison.HI_Flux(1:top_n)];

figure('Position', [100, 100, 1400, 900]);
b = barh(top_rxn_data);
b(1).FaceColor = [0.2 0.6 0.8];  % S6 color
b(2).FaceColor = [0.8 0.2 0.2];  % HI color

% Create labels with both ID and name
tick_labels = cell(top_n, 1);
for i = 1:top_n
    if length(top_rxn_names{i}) > 50
        tick_labels{i} = sprintf('%s: %s...', top_reactions{i}, top_rxn_names{i}(1:47));
    else
        tick_labels{i} = sprintf('%s: %s', top_reactions{i}, top_rxn_names{i});
    end
end

set(gca, 'YTickLabel', tick_labels);
set(gca, 'YDir', 'reverse');  % Top reaction at top
set(gca, 'FontSize', 8);
xlabel('Reaction Flux (mmol/gDW/hr)');
ylabel('Reaction');
title('Top 30 Most Different Reactions: S6 vs HI');
legend({'S6g', 'HI'}, 'Location', 'best');
grid on;

saveas(gcf, 'Top_differential_reactions_S6_HI.png');
saveas(gcf, 'Top_differential_reactions_S6_HI.fig');

%% Step 7: Heatmap of top variable reactions across all stages

% Calculate coefficient of variation for each reaction
reaction_cv = std(reaction_table_active{:,:}, 0, 2) ./ (mean(abs(reaction_table_active{:,:}), 2) + 1e-9);

% Select top 50 most variable reactions
[~, variable_idx] = sort(reaction_cv, 'descend');
top_variable_n = min(50, length(variable_idx));
top_variable_reactions = active_reactions(variable_idx(1:top_variable_n));
top_variable_names = active_rxn_names(variable_idx(1:top_variable_n));

% Create heatmap labels
heatmap_labels = cell(top_variable_n, 1);
for i = 1:top_variable_n
    if length(top_variable_names{i}) > 40
        heatmap_labels{i} = sprintf('%s: %s...', top_variable_reactions{i}, top_variable_names{i}(1:37));
    else
        heatmap_labels{i} = sprintf('%s: %s', top_variable_reactions{i}, top_variable_names{i});
    end
end

figure('Position', [100, 100, 1400, 1200]);
h1 = heatmap(stages, heatmap_labels, reaction_table_active{variable_idx(1:top_variable_n), :});
h1.Title = 'Top 50 Most Variable Reactions Across Developmental Stages';
h1.XLabel = 'Stage';
h1.YLabel = 'Reaction';
h1.Colormap = redbluecmap;
h1.CellLabelColor = 'none';
h1.FontSize = 8;

saveas(gcf, 'Reaction_heatmap_top_variable.png');
saveas(gcf, 'Reaction_heatmap_top_variable.fig');

%% Step 8: PCA on reaction profiles

% Perform PCA on reaction data (using active reactions only)
[rxn_coeff, rxn_scores, rxn_latent, ~, rxn_explained] = pca(reaction_table_active{:,:}');

figure('Position', [100, 100, 1000, 800]);

% Plot PC1 vs PC2
colors_stages = [
    0.5 0.5 0.5   % S0 - gray
    1 1 0         % S1 - yellow
    0 1 0         % S2 - green
    1 0 0         % S3 - red
    1 0 1         % S4 - magenta
    0 1 1         % S5 - cyan
    0 0 1         % S6 - blue
    0 0 0         % HI - black
];

hold on;
for i = 1:length(stages)
    scatter(rxn_scores(i, 1), rxn_scores(i, 2), 200, ...
            colors_stages(i,:), 'filled', 'DisplayName', stages{i});
    text(rxn_scores(i, 1), rxn_scores(i, 2), ['  ' stages{i}], ...
         'FontSize', 12, 'FontWeight', 'bold');
end

xlabel(sprintf('PC1 (%.1f%% variance)', rxn_explained(1)));
ylabel(sprintf('PC2 (%.1f%% variance)', rxn_explained(2)));
title('PCA of Reaction-Level Metabolic Profiles');
legend('Location', 'best');
grid on;
hold off;

saveas(gcf, 'Reaction_PCA.png');
saveas(gcf, 'Reaction_PCA.fig');

%% Step 9: Identify reactions driving PC1 and PC2

% Find reactions with highest loadings
[~, pc1_top_idx] = sort(abs(rxn_coeff(:, 1)), 'descend');
[~, pc2_top_idx] = sort(abs(rxn_coeff(:, 2)), 'descend');

fprintf('\n=== Top 15 Reactions Driving PC1 ===\n');
pc1_drivers = table(active_reactions(pc1_top_idx(1:15)), ...
                   active_rxn_names(pc1_top_idx(1:15)), ...
                   rxn_coeff(pc1_top_idx(1:15), 1), ...
                   'VariableNames', {'Reaction_ID', 'Reaction_Name', 'PC1_Loading'});
disp(pc1_drivers);

fprintf('\n=== Top 15 Reactions Driving PC2 ===\n');
pc2_drivers = table(active_reactions(pc2_top_idx(1:15)), ...
                   active_rxn_names(pc2_top_idx(1:15)), ...
                   rxn_coeff(pc2_top_idx(1:15), 2), ...
                   'VariableNames', {'Reaction_ID', 'Reaction_Name', 'PC2_Loading'});
disp(pc2_drivers);

% Save PC drivers
writetable(pc1_drivers, 'Stages_Reaction_PC1_drivers.csv');
writetable(pc2_drivers, 'Stages_Reaction_PC2_drivers.csv');

%% Step 10: Create summary statistics table

summary_stats = table();
summary_stats.Reaction_ID = active_reactions;
summary_stats.Reaction_Name = active_rxn_names;
summary_stats.Subsystem = active_rxn_subsystems;
summary_stats.Mean_AbsFlux = mean(abs(reaction_table_active{:,:}), 2);
summary_stats.Std_Flux = std(reaction_table_active{:,:}, 0, 2);
summary_stats.Max_AbsFlux = max(abs(reaction_table_active{:,:}), [], 2);
summary_stats.CV = reaction_cv;
summary_stats.S6_vs_HI_Diff = s6_hi_diff;
summary_stats.S6_vs_HI_AbsDiff = abs(s6_hi_diff);

% Sort by mean absolute flux
summary_stats = sortrows(summary_stats, 'Mean_AbsFlux', 'descend');

fprintf('\n=== Top 20 Most Active Reactions (by mean absolute flux) ===\n');
disp(summary_stats(1:min(20, height(summary_stats)), :));

writetable(summary_stats, 'Reaction_summary_statistics.csv');

%% Step 11a: Developmental progression for specific reactions of interest (glycolysis)

% You can define specific reactions of interest here
% Example: key reactions from central metabolism
key_reaction_ids = {
    'ATPS4m',        % ATP synthase (mitochondrial)
    'GAPD',          % Glycolysis
    'G6PDH2r',       % PPP
    'CSm',           % Citric acid cycle (citrate synthase)
    %'SUCD1m',        % Succinate dehydrogenase
    'AKGDm',         % Alpha-ketoglutarate dehydrogenase
    'PDHm',          % Pyruvate dehydrogenase
    'HEX1',          % Hexokinase (glucose phosphorylation)
    'PYK',           % Pyruvate kinase
    'LDH_L'          % Lactate dehydrogenase
    %'EX_o2_e'        % Oxygen uptake
    %'EX_glc__D_e'    % Glucose uptake
};

% Find matches in the model
matched_reactions = {};
matched_names = {};
for i = 1:length(key_reaction_ids)
    idx = find(strcmp(model0.rxns, key_reaction_ids{i}));
    if ~isempty(idx) && active_reactions_mask(idx)
        matched_reactions{end+1} = model0.rxns{idx};
        matched_names{end+1} = model0.rxnNames{idx};
    else
        fprintf('Warning: Reaction "%s" not found or not active\n', key_reaction_ids{i});
    end
end

if ~isempty(matched_reactions)
    % Create line plot showing progression
    figure('Position', [100, 100, 1400, 600]);

    colors = turbo(length(matched_reactions));  % or jet, hsv, parula
   % colors = lines(length(matched_reactions));
   
    hold on;
    
    for i = 1:length(matched_reactions)
        rxn = matched_reactions{i};
        rxn_idx = find(strcmp(active_reactions, rxn));
        
        if ~isempty(rxn_idx)
            flux_progression = reaction_table_active{rxn_idx, :};
            plot(1:length(stages), flux_progression, '-o', 'LineWidth', 2, ...
                 'MarkerSize', 8, 'Color', colors(i,:), ...
                 'DisplayName', sprintf('%s: %s', rxn, matched_names{i}));
        end
    end
    
    xticks(1:length(stages));
    xticklabels(stages);
    xlabel('Developmental Stage');
    ylabel('Reaction Flux (mmol/gDW/hr)');
    title('Key Reactions Across Development');
    legend('Location', 'best', 'Interpreter', 'none');
    grid on;
    hold off;
    
    %saveas(gcf, 'Key_reactions_developmental_progression.png');
    %saveas(gcf, 'Key_reactions_developmental_progression.fig');
end
%% Step 11b: Developmental progression for specific reactions of interest (TCA cycle)

% You can define specific reactions of interest here
% Example: key reactions from central metabolism
key_reaction_ids = {
    'ATPS4m',        % ATP synthase (mitochondrial)
    'GAPD',          % Glycolysis
    'G6PDH2r',       % PPP
    'CSm',           % Citric acid cycle (citrate synthase)
    %'SUCD1m',        % Succinate dehydrogenase
    'AKGDm',         % Alpha-ketoglutarate dehydrogenase
    'PDHm',          % Pyruvate dehydrogenase
    'HEX1',          % Hexokinase (glucose phosphorylation)
    'PYK',           % Pyruvate kinase
    'LDH_L'          % Lactate dehydrogenase
    %'EX_o2_e'        % Oxygen uptake
    %'EX_glc__D_e'    % Glucose uptake
};

% Find matches in the model
matched_reactions = {};
matched_names = {};
for i = 1:length(key_reaction_ids)
    idx = find(strcmp(model0.rxns, key_reaction_ids{i}));
    if ~isempty(idx) && active_reactions_mask(idx)
        matched_reactions{end+1} = model0.rxns{idx};
        matched_names{end+1} = model0.rxnNames{idx};
    else
        fprintf('Warning: Reaction "%s" not found or not active\n', key_reaction_ids{i});
    end
end

if ~isempty(matched_reactions)
    % Create line plot showing progression
    figure('Position', [100, 100, 1400, 600]);

    colors = turbo(length(matched_reactions));  % or jet, hsv, parula
   % colors = lines(length(matched_reactions));
   
    hold on;
    
    for i = 1:length(matched_reactions)
        rxn = matched_reactions{i};
        rxn_idx = find(strcmp(active_reactions, rxn));
        
        if ~isempty(rxn_idx)
            flux_progression = reaction_table_active{rxn_idx, :};
            plot(1:length(stages), flux_progression, '-o', 'LineWidth', 2, ...
                 'MarkerSize', 8, 'Color', colors(i,:), ...
                 'DisplayName', sprintf('%s: %s', rxn, matched_names{i}));
        end
    end
    
    xticks(1:length(stages));
    xticklabels(stages);
    xlabel('Developmental Stage');
    ylabel('Reaction Flux (mmol/gDW/hr)');
    title('Key Reactions Across Development');
    legend('Location', 'best', 'Interpreter', 'none');
    grid on;
    hold off;
    
    %saveas(gcf, 'Key_reactions_developmental_progression.png');
    %saveas(gcf, 'Key_reactions_developmental_progression.fig');
end

%% Step 12: Analyze reactions by subsystem

% Group reactions by subsystem and show top reactions in each
unique_subsystems = unique(vertcat(active_rxn_subsystems{:}));

fprintf('\n=== Top 5 Most Different Reactions per Subsystem (S6 vs HI) ===\n');
for i = 1:min(10, length(unique_subsystems))  % Show top 10 subsystems
    subsys = unique_subsystems{i};
    
    % Find reactions in this subsystem
    subsys_mask = false(length(active_reactions), 1);
    for j = 1:length(active_reactions)
        if any(strcmp(active_rxn_subsystems{j}, subsys))
            subsys_mask(j) = true;
        end
    end
    
    if sum(subsys_mask) > 0
        subsys_reactions = s6_hi_comparison(ismember(s6_hi_comparison.Reaction_ID, active_reactions(subsys_mask)), :);
        subsys_reactions = sortrows(subsys_reactions, 'Abs_Difference', 'descend');
        
        fprintf('\n--- %s ---\n', subsys);
        disp(subsys_reactions(1:min(5, height(subsys_reactions)), {'Reaction_ID', 'Reaction_Name', 'S6_Flux', 'HI_Flux', 'Difference'}));
    end
end




%% Enhanced Volcano Plot: Normalized Difference vs Scaled Flux

% Calculate normalized difference (already in your code)
norm_diff_original = s6_hi_diff / max(abs(s6_hi_diff));

% Create directional normalized difference based on Step 5a logic
% S6 "greater" in direction: abs(S6_flux) > abs(HI_flux)
S6_greater_mask = (abs(S6_HI_comparison.S6_Flux) > abs(S6_HI_comparison.HI_Flux));
% S6 "less" in direction: abs(S6_flux) < abs(HI_flux)
S6_less_mask = (abs(S6_HI_comparison.S6_Flux) < abs(S6_HI_comparison.HI_Flux));

% Create directional normalized difference
% Positive for S6_greater, negative for S6_less
norm_diff = S6_HI_comparison.Abs_Normalized_Difference;
norm_diff(S6_less_mask) = -norm_diff(S6_less_mask);

% Calculate log10 of mean absolute flux
mean_abs_flux = mean(abs([S6_HI_comparison.S6_Flux, S6_HI_comparison.HI_Flux]), 2);
log_mean_flux = log10(mean_abs_flux + 1e-9);  % Add small constant to avoid log(0)

% Identify top 15 reactions on each side using Step 5a logic
% S6 greater: highest Abs_Normalized_Difference where abs(S6) > abs(HI)
S6_greater_indices = find(S6_greater_mask);
[~, sort_idx] = sort(S6_HI_comparison.Abs_Normalized_Difference(S6_greater_indices), 'descend');
top15_S6_greater = S6_greater_indices(sort_idx(1:min(15, length(sort_idx))));

% S6 less: highest Abs_Normalized_Difference where abs(S6) < abs(HI)
S6_less_indices = find(S6_less_mask);
[~, sort_idx] = sort(S6_HI_comparison.Abs_Normalized_Difference(S6_less_indices), 'descend');
top15_S6_less = S6_less_indices(sort_idx(1:min(15, length(sort_idx))));

% Create the volcano plot
figure('Position', [100, 100, 1200, 900]);
hold on;

% Plot all points in gray
scatter(norm_diff, log_mean_flux, 40, [0.7 0.7 0.7], 'filled', ...
    'MarkerFaceAlpha', 0.4, 'DisplayName', 'All reactions');

% Highlight top 15 S6 > HI (positive side) in blue
scatter(norm_diff(top15_S6_greater), log_mean_flux(top15_S6_greater), ...
    40, [0.2 0.4 0.8], 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1, ...
    'DisplayName', 'Top 15 S6 > HI');

% Highlight top 15 S6 < HI (negative side) in red
scatter(norm_diff(top15_S6_less), log_mean_flux(top15_S6_less), ...
    40, [0.8 0.2 0.2], 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1, ...
    'DisplayName', 'Top 15 S6 < HI');

% Add labels for highlighted points
% For S6 > HI
for i = 1:length(top15_S6_greater)
    idx = top15_S6_greater(i);
    text(norm_diff(idx), log_mean_flux(idx), ...
        ['  ' S6_HI_comparison.Reaction_ID{idx}], ...
        'FontSize', 8, 'Color', [0.2 0.4 0.8], 'FontWeight', 'bold');
end

% For S6 < HI
for i = 1:length(top15_S6_less)
    idx = top15_S6_less(i);
    text(norm_diff(idx), log_mean_flux(idx), ...
        ['  ' S6_HI_comparison.Reaction_ID{idx}], ...
        'FontSize', 8, 'Color', [0.8 0.2 0.2], 'FontWeight', 'bold');
end

% Add vertical line at x=0
y_limits = ylim;
plot([0 0], y_limits, 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');

% Labels and formatting
xlabel('Normalized Difference (S6 - HI) / max|Difference|', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('log_{10}(Mean Absolute Flux)', 'FontSize', 12, 'FontWeight', 'bold');
title('Volcano Plot: Flux Changes Between S6 and HI', 'FontSize', 14, 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 10);
grid on;
box on;
set(gca, 'FontSize', 11);

hold off;

% Save the figure
saveas(gcf, 'Volcano_plot_normalized_diff_scaled_flux.png');
saveas(gcf, 'Volcano_plot_normalized_diff_scaled_flux.fig');

%% Export Volcano Plot Data for GraphPad Prism

% Create a comprehensive table with all plotting information
volcano_export = table();

% Add basic identifiers
volcano_export.Reaction_ID = S6_HI_comparison.Reaction_ID;
volcano_export.Reaction_Name = S6_HI_comparison.Reaction_Name;
volcano_export.Subsystem = S6_HI_comparison.Subsystem;

% Add the plot coordinates
volcano_export.X_NormDiff = norm_diff;  % X-axis: normalized difference
volcano_export.Y_LogMeanFlux = log_mean_flux;  % Y-axis: log10(mean flux)

% Add flux values for reference
volcano_export.S6_Flux = S6_HI_comparison.S6_Flux;
volcano_export.HI_Flux = S6_HI_comparison.HI_Flux;
volcano_export.Abs_Normalized_Difference = S6_HI_comparison.Abs_Normalized_Difference;

% Create categorical labels for highlighting
point_category = repmat({'All reactions'}, height(S6_HI_comparison), 1);
point_category(top15_S6_greater) = {'Top 15 S6 > HI'};
point_category(top15_S6_less) = {'Top 15 S6 < HI'};
volcano_export.Category = point_category;

% Add color codes for GraphPad (RGB values 0-255)
color_codes = repmat({'180,180,180'}, height(S6_HI_comparison), 1);  % Gray for all
color_codes(top15_S6_greater) = {'51,102,204'};  % Blue for S6 > HI
color_codes(top15_S6_less) = {'204,51,51'};  % Red for S6 < HI
volcano_export.Color_RGB = color_codes;

% Add a label flag (1 = show label, 0 = no label)
show_label = zeros(height(S6_HI_comparison), 1);
show_label(top15_S6_greater) = 1;
show_label(top15_S6_less) = 1;
volcano_export.Show_Label = show_label;

% Sort by category to organize the data
volcano_export = sortrows(volcano_export, 'Category');

% Save the complete dataset
writetable(volcano_export, 'output/Volcano_plot_data_complete.csv');

% Also create separate files for each category (easier for GraphPad import)
all_reactions = volcano_export(strcmp(volcano_export.Category, 'All reactions'), :);
top_S6_greater = volcano_export(strcmp(volcano_export.Category, 'Top 15 S6 > HI'), :);
top_S6_less = volcano_export(strcmp(volcano_export.Category, 'Top 15 S6 < HI'), :);

writetable(all_reactions, 'output/Volcano_all_reactions.csv');
writetable(top_S6_greater, 'output/Volcano_top15_S6_greater.csv');
writetable(top_S6_less, 'output/Volcano_top15_S6_less.csv');