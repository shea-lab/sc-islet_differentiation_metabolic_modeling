%% Reaction-level Flux Analysis and Visualization
% Compare individual reactions between Vehicle and WY

%% Step 1: Extract reaction information and organize flux data

fprintf('Total reactions in model: %d\n', length(model0.rxns));

% Initialize storage for reaction fluxes
reaction_flux = struct();
stages = {'WY', 'Veh', 'HI'};
flux_arrays = {fluxr16WY, fluxr16Veh, fluxr1hi};

% Store flux values for each stage
for stage_idx = 1:length(stages)
    stage = stages{stage_idx};
    reaction_flux.(stage) = flux_arrays{stage_idx};
end

% Create table with reaction names and fluxes
reaction_table = array2table([reaction_flux.WY, reaction_flux.Veh, reaction_flux.HI], ...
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

fprintf('Active reactions (|flux| > %.3f): %d/%d\n', ...
        activity_threshold, sum(active_reactions_mask), length(model0.rxns));

%% Step 3: Get subsystem annotations for active reactions
% This helps with interpretation later
active_rxn_subsystems = model0.subSystems(active_reactions_mask);
active_rxn_names = model0.rxnNames(active_reactions_mask);

%% Step 4: Compare Veh and WY reactions specifically

% Calculate fold changes and differences Veh and WY
WY_veh_ratio = reaction_table_active.WY ./ (reaction_table_active.Veh + 1e-9);
WY_veh_log2FC = log2((abs(reaction_table_active.WY) + 1e-6) ./ (abs(reaction_table_active.Veh) + 1e-6));
WY_veh_diff = reaction_table_active.WY - reaction_table_active.Veh;

% Calculate different scaling metrics
% 1. Absolute difference (raw change)
abs_diff = abs(WY_veh_diff);

% 2. Normalized difference (difference per reaction/maximum abs diff in set
norm_diff = WY_veh_diff / max(abs_diff);
abs_norm_diff = abs(norm_diff);

% 3. Percent change relative to the maximum flux in either condition
max_flux = max(abs(reaction_table_active.WY), abs(reaction_table_active.Veh));
percent_change = 100 * abs(WY_veh_diff) ./ (max_flux + 1e-9);

% 4. Z-score (how many standard deviations from the mean difference)
mean_diff = mean(abs(WY_veh_diff));
std_diff = std(abs(WY_veh_diff));
z_score = (abs(WY_veh_diff) - mean_diff) / std_diff;

% 5. Scaled difference (difference divided by mean flux across both conditions)
mean_flux_both = (abs(reaction_table_active.WY) + abs(reaction_table_active.Veh)) / 2;
scaled_diff = abs(WY_veh_diff) ./ (mean_flux_both + 1e-6);

% Create comparison table
WY_Veh_comparison = table(active_reactions, ...
                        active_rxn_names, ...
                        active_rxn_subsystems, ...
                        reaction_table_active.WY, ...
                        reaction_table_active.Veh, ...
                        WY_veh_diff, ...
                        WY_veh_ratio, ...
                        WY_veh_log2FC, ...
                        abs_diff, ...
                        norm_diff, ...
                        abs_norm_diff, ...
                        percent_change, ...
                        z_score, ...
                        scaled_diff, ...
                        'VariableNames', {'Reaction_ID', 'Reaction_Name', 'Subsystem', ...
                                         'WY_Flux', 'Veh_Flux', 'Difference', 'Ratio', 'Log2FC', ...
                                         'Abs_Difference', 'Normalized_Difference', 'Abs_Normalized_Difference', ...
                                         'Percent_Change', 'Z_Score', 'Scaled_Difference'}); %These are your options for sorting

% Indicate sort method here (default is absolute normalized difference)
sort_metric = 'Abs_Normalized_Difference' % options are listed above

% Sort based on chosen metrix
WY_Veh_comparison = sortrows(WY_Veh_comparison, sort_metric, 'descend');

fprintf('\n=== Top 25 Most Different Reactions: WY vs Vehicle ===\n');
fprintf('Sorted by: %s\n', sort_metric);
disp(WY_Veh_comparison(1:min(25, height(WY_Veh_comparison)), {'Reaction_ID', 'Reaction_Name', 'Subsystem', 'WY_Flux', 'Veh_Flux', 'Difference', 'Normalized_Difference', sort_metric}));

% Save comparison
writetable(WY_Veh_comparison, 'WY_vs_Veh_reaction_comparison.csv');

%% Step 5a: Identify reactions with largest differences in either directions (again this is functionally useless)

fprintf('\n=== Top 25 Reactions: WY Greater than Vehicle ===\n');
WY_higher = sortrows(WY_Veh_comparison, 'Normalized_Difference', 'descend');
disp(WY_higher(1:min(25, height(WY_higher)), {'Reaction_ID', 'Reaction_Name', 'Subsystem', 'WY_Flux', 'Veh_Flux', 'Difference', 'Normalized_Difference'}));

fprintf('\n=== Top 25 Reactions: WY Less than Vehicle ===\n');
Veh_higher = sortrows(WY_Veh_comparison, 'Normalized_Difference', 'ascend');
disp(Veh_higher(1:min(25, height(Veh_higher)), {'Reaction_ID', 'Reaction_Name', 'Subsystem', 'WY_Flux', 'Veh_Flux', 'Difference', 'Normalized_Difference'}));
%% Step 5b: Identify reactions with largest directional differences WY vs Vehicle (sign-aware)

WY_flux = WY_Veh_comparison.WY_Flux;
Veh_flux = WY_Veh_comparison.Veh_Flux;

% WY "greater" in direction:
WY_greater_mask = (abs(WY_flux) > abs(Veh_flux));

% WY "less" in direction:
WY_less_mask = (abs(WY_flux) < abs(Veh_flux));

% Get tables for each
WY_greater_table = WY_Veh_comparison(WY_greater_mask, :);
WY_greater_table = sortrows(WY_greater_table, sort_metric, 'descend');

WY_less_table = WY_Veh_comparison(WY_less_mask, :);
WY_less_table = sortrows(WY_less_table, sort_metric, 'descend');

fprintf('\n=== Top 25 Reactions: WY Flux Greater Than Vehicle (by direction/sign) ===\n');
disp(WY_greater_table(1:min(25, height(WY_greater_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'Subsystem', 'WY_Flux', 'Veh_Flux', 'Difference', 'Normalized_Difference', sort_metric}));

fprintf('\n=== Top 25 Reactions: WY Flux Less Than Vehicle (by direction/sign) ===\n');
disp(WY_less_table(1:min(25, height(WY_less_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'Subsystem', 'WY_Flux', 'Veh_Flux', 'Difference', 'Normalized_Difference', sort_metric}));

writetable(WY_greater_table, 'WY_vs_Veh_reactions_greater.csv');
writetable(WY_less_table, 'WY_vs_Veh_reactions_less.csv');

%% Step 5c: Identify top 25 reactions with direction reversal from Vehicle to WY

% Logical mask for direction reversal
flux_direction_reversal_mask = ...
    ((WY_flux > 0) & (Veh_flux < 0)) | ((WY_flux < 0) & (Veh_flux > 0));

reversal_table = WY_Veh_comparison(flux_direction_reversal_mask, :);
reversal_table = sortrows(reversal_table, sort_metric, 'descend');

fprintf('\n=== Top 25 Reactions: Direction Reversal (WY vs Vehicle) ===\n');
fprintf('Total reactions flipped: %d\n', height(reversal_table));
disp(reversal_table(1:min(25, height(reversal_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'WY_Flux', 'Veh_Flux', 'Difference', 'Normalized_Difference', sort_metric}));
%% Step 5d: Flag reactions switching between zero and nonzero (WY vs Vehicle)

nearzero_threshold = 0.0005; % you can adjust this as needed

WY_is_zero = abs(WY_flux) < nearzero_threshold;
Veh_is_zero = abs(Veh_flux) < nearzero_threshold;

% Find reactions switching from zero (Veh) to nonzero (WY)
zero_to_nonzero_mask = Veh_is_zero & ~WY_is_zero;

% Find reactions switching from nonzero (Veh) to zero (WY)
nonzero_to_zero_mask = ~Veh_is_zero & WY_is_zero;

% Combine for a bidirectional switch mask (optional)
switch_either_mask = zero_to_nonzero_mask | nonzero_to_zero_mask;

% Create tables and sort
zero_to_nonzero_table = WY_Veh_comparison(zero_to_nonzero_mask, :);
zero_to_nonzero_table = sortrows(zero_to_nonzero_table, sort_metric, 'descend');

nonzero_to_zero_table = WY_Veh_comparison(nonzero_to_zero_mask, :);
nonzero_to_zero_table = sortrows(nonzero_to_zero_table, sort_metric, 'descend');

switch_either_table = WY_Veh_comparison(switch_either_mask, :);
switch_either_table = sortrows(switch_either_table, sort_metric, 'descend');

fprintf('\n=== Top 25 Reactions switched from zero (Vehicle) to nonzero (WY) ===\n');
fprintf('Total reactions switched "on": %d\n', height(zero_to_nonzero_table));
disp(zero_to_nonzero_table(1:min(25, height(zero_to_nonzero_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'WY_Flux', 'Veh_Flux', 'Difference', 'Normalized_Difference', sort_metric}));

fprintf('\n=== Top 25 Reactions switched from nonzero (Vehicle) to zero (WY) ===\n');
fprintf('Total reactions switched "off": %d\n', height(nonzero_to_zero_table));
disp(nonzero_to_zero_table(1:min(25, height(nonzero_to_zero_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'WY_Flux', 'Veh_Flux', 'Difference', 'Normalized_Difference', sort_metric}));
    
fprintf('\n=== Top 25 Reactions switched between zero and nonzero (either direction) ===\n');
disp(switch_either_table(1:min(25, height(switch_either_table)), ...
    {'Reaction_ID', 'Reaction_Name', 'WY_Flux', 'Veh_Flux', 'Difference', 'Normalized_Difference', sort_metric}));

% Optionally save
writetable(zero_to_nonzero_table, 'WY_vs_Veh_zero_to_nonzero.csv');
writetable(nonzero_to_zero_table, 'WY_vs_Veh_nonzero_to_zero.csv');
writetable(switch_either_table, 'WY_vs_Veh_zero_nonzero_switch_either.csv');
%% Step 6: Bar plot of top differential reactions

% Get top 30 most different reactions
top_n = min(30, height(WY_Veh_comparison));
top_reactions = WY_Veh_comparison.Reaction_ID(1:top_n);
top_rxn_names = WY_Veh_comparison.Reaction_Name(1:top_n);

% Extract data for these reactions
top_rxn_data = [WY_Veh_comparison.WY_Flux(1:top_n), ...
                WY_Veh_comparison.Veh_Flux(1:top_n)];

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
title('Top 30 Most Different Reactions: WY vs Vehicle');
legend({'WY', 'Vehicle'}, 'Location', 'best');
grid on;

%saveas(gcf, 'Top_differential_reactions_S6_HI.png');
%saveas(gcf, 'Top_differential_reactions_S6_HI.fig');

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

% Get flux data for top variable reactions
flux_data = reaction_table_active{variable_idx(1:top_variable_n), :};

% Row-normalized (each reaction scaled 0-1 by its own max)
flux_data_row_norm = flux_data ./ max(abs(flux_data), [], 2);
flux_data_row_norm(isnan(flux_data_row_norm)) = 0;
    
figure('Position', [100, 100, 1400, 1200]);
h2 = heatmap(stages, heatmap_labels, flux_data_row_norm);
h2.Title = 'Top 50 Most Variable Reactions - Normalized by Reaction Max';
h2.XLabel = 'Stage';
h2.YLabel = 'Reaction';
h2.Colormap = redbluecmap;
h2.ColorLimits = [-1 1];
h2.CellLabelColor = 'none';
h2.FontSize = 8;

%saveas(gcf, 'Reaction_heatmap_normalized_by_row.png');
%saveas(gcf, 'Reaction_heatmap_normalized_by_row.fig');

% Z-score heat map
% This emphasizes patterns regardless of absolute magnitude
    flux_data_zscore = (flux_data - mean(flux_data, 2)) ./ std(flux_data, 0, 2);
    flux_data_zscore(isnan(flux_data_zscore)) = 0;
    
    figure('Position', [100, 100, 1400, 1200]);
    h3 = heatmap(stages, heatmap_labels, flux_data_zscore);
    h3.Title = 'Top 50 Most Variable Reactions - Z-score Normalized';
    h3.XLabel = 'Stage';
    h3.YLabel = 'Reaction';
    h3.Colormap = redbluecmap;
    h3.ColorLimits = [-3 3];
    h3.CellLabelColor = 'none';
    h3.FontSize = 8;
    
   
    %saveas(gcf, 'Reaction_heatmap_zscore_normalized.png');
    %saveas(gcf, 'Reaction_heatmap_zscore_normalized.fig');

%% Step 8: PCA on reaction profiles

% Perform PCA on reaction data (using active reactions only)
[rxn_coeff, rxn_scores, rxn_latent, ~, rxn_explained] = pca(reaction_table_active{:,:}');

figure('Position', [100, 100, 1000, 800]);

% Plot PC1 vs PC2
colors_stages = [
    1 0 1         % WY - magenta
    0 1 1         % Vehicle - cyan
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
writetable(pc1_drivers, 'Reaction_PC1_drivers.csv');
writetable(pc2_drivers, 'Reaction_PC2_drivers.csv');

%% Step 10: Create summary statistics table

summary_stats = table();
summary_stats.Reaction_ID = active_reactions;
summary_stats.Reaction_Name = active_rxn_names;
summary_stats.Subsystem = active_rxn_subsystems;
summary_stats.Mean_AbsFlux = mean(abs(reaction_table_active{:,:}), 2);
summary_stats.Std_Flux = std(reaction_table_active{:,:}, 0, 2);
summary_stats.Max_AbsFlux = max(abs(reaction_table_active{:,:}), [], 2);
summary_stats.CV = reaction_cv;
summary_stats.WY_vs_Veh_Diff = WY_veh_diff;
summary_stats.WY_vs_Veh_AbsDiff = abs(WY_veh_diff);
summary_stats.WY_vs_Veh_NormDiff = norm_diff;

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
        subsys_reactions = WY_Veh_comparison(ismember(WY_Veh_comparison.Reaction_ID, active_reactions(subsys_mask)), :);
        subsys_reactions = sortrows(subsys_reactions, 'Abs_Difference', 'descend');
        
        fprintf('\n--- %s ---\n', subsys);
        disp(subsys_reactions(1:min(5, height(subsys_reactions)), {'Reaction_ID', 'Reaction_Name', 'S6_Flux', 'HI_Flux', 'Difference'}));
    end
end

%% Step 13: Volcano plot (WY vs Veh) with scaled metric

figure('Position', [100, 100, 1000, 800]);

% Use normalized difference for y-axis and log2 ratio for x-axis
mean_flux = mean(abs([WY_Veh_comparison.WY_Flux, WY_Veh_comparison.Veh_Flux]), 2);
fold_change = log2(abs(WY_Veh_comparison.WY_Flux) ./ (abs(WY_Veh_comparison.Veh_Flux) + 1e-9));

% Replace infinite values
fold_change(isinf(fold_change)) = sign(fold_change(isinf(fold_change))) * 10;

% Color by absolute normalized difference (most different = red, 0-1 scale)
scatter(fold_change, mean_flux, 50, WY_Veh_comparison.Abs_Normalized_Difference, 'filled', 'MarkerFaceAlpha', 0.6);
colorbar;
colormap(hot);
caxis([0 1]);  % Set color axis from 0 to 1
xlabel('Log2 Fold Change (WY/Vehicle)');
ylabel('Mean Absolute Flux');
title('Reaction Changes: WY vs Vehicle (colored by Normalized Difference magnitude)');
grid on;

% Highlight top reactions by absolute normalized difference
top_to_highlight = 15;
hold on;
scatter(fold_change(1:top_to_highlight), mean_flux(1:top_to_highlight), ...
        100, 'g', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
hold off;

saveas(gcf, 'Reaction_volcano_plot_WY_Veh.png');
saveas(gcf, 'Reaction_volcano_plot_WY_Veh.fig');
%% Summary
fprintf('\n=== Reaction-level analysis complete ===\n');
fprintf('Generated figures:\n');
fprintf('  - Top_differential_reactions_S6_HI.png\n');
fprintf('  - Reaction_heatmap_top_variable.png\n');
fprintf('  - Reaction_PCA.png\n');
fprintf('  - Key_reactions_developmental_progression.png\n');
fprintf('  - Reaction_volcano_plot_S6_HI.png\n');
fprintf('\nGenerated data files:\n');
fprintf('  - S6_vs_HI_reaction_comparison.csv\n');
fprintf('  - Reaction_summary_statistics.csv\n');
fprintf('  - Reaction_PC1_drivers.csv\n');
fprintf('  - Reaction_PC2_drivers.csv\n');