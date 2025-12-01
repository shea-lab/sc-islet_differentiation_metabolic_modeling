%% Subsystem-level Flux Analysis and Visualization
% Compare metabolic subsystems between different developmental stages
% ENHANCED: Now tracks net flux for bidirectional pathways

%% Step 1: Extract subsystem information and calculate total flux per subsystem

% Get unique subsystems
all_subsystems = unique(vertcat(model0.subSystems{:}));
fprintf('Found %d unique subsystems in model\n', length(all_subsystems));

% ============= NEW: Define bidirectional subsystems =============
bidirectional_subsystems = {
    'Glycolysis/gluconeogenesis'
    'Pyruvate metabolism'
    'Amino acid metabolism'
    'Alanine and aspartate metabolism'
    'Glutamate metabolism'
    'Arginine and Proline Metabolism'
};

fprintf('Tracking %d bidirectional subsystems separately\n', length(bidirectional_subsystems));
% ================================================================

% Initialize storage for subsystem fluxes
subsystem_flux = struct();
subsystem_flux_net = struct();  % NEW: storage for net flux
stages = {'S6', 'PPARsim', 'HI'};
flux_arrays = {fluxr16a, fluxr16WY, fluxr1hi};

% ============= MODIFIED: Calculate both absolute and net flux =============
for stage_idx = 1:length(stages)
    stage = stages{stage_idx};
    flux = flux_arrays{stage_idx};
    
    subsystem_totals = zeros(length(all_subsystems), 1);
    subsystem_net = zeros(length(all_subsystems), 1);  % NEW: track net flux
    
    for i = 1:length(all_subsystems)
        subsys = all_subsystems{i};
        
        % Find reactions in this subsystem
        rxn_in_subsys = false(length(model0.rxns), 1);
        for j = 1:length(model0.rxns)
            if any(strcmp(model0.subSystems{j}, subsys))
                rxn_in_subsys(j) = true;
            end
        end
        
        % Calculate absolute flux (for all subsystems)
        subsystem_totals(i) = sum(abs(flux(rxn_in_subsys)));
        
        % NEW: Calculate net flux (for directionality analysis)
        subsystem_net(i) = sum(flux(rxn_in_subsys));
    end
    
    subsystem_flux.(stage) = subsystem_totals;
    subsystem_flux_net.(stage) = subsystem_net;  % NEW: store net flux
end
% ===========================================================================

% Create table (absolute flux)
subsystem_table = array2table([subsystem_flux.S6, subsystem_flux.PPARsim, ...
                                 subsystem_flux.HI], ...
                              'VariableNames', stages, ...
                              'RowNames', all_subsystems);

% ============= NEW: Create tables for net flux and directionality =============
subsystem_table_net = array2table([subsystem_flux_net.S6, subsystem_flux_net.PPARsim, ...
                                   subsystem_flux_net.HI], ...
                                  'VariableNames', stages, ...
                                  'RowNames', all_subsystems);

% Calculate directionality ratio (net/absolute)
subsystem_directionality = subsystem_table_net{:,:} ./ (subsystem_table{:,:} + 1e-10);

subsystem_table_directionality = array2table(subsystem_directionality, ...
                                             'VariableNames', stages, ...
                                             'RowNames', all_subsystems);

fprintf('Net flux and directionality tables created\n');
% ==============================================================================

fprintf('\nSubsystem flux table created\n');

%% Step 2: Filter for active subsystems (remove zero/near-zero activity)

% Calculate max flux across all stages for each subsystem
max_flux_per_subsystem = max(subsystem_table{:,:}, [], 2);

% Keep subsystems with meaningful activity (threshold: 0.1 mmol/gDW/hr total)
activity_threshold = 0.001;
active_subsystems_mask = max_flux_per_subsystem > activity_threshold;
active_subsystems = all_subsystems(active_subsystems_mask);
subsystem_table_active = subsystem_table(active_subsystems_mask, :);

fprintf('Active subsystems (flux > %.2f): %d/%d\n', ...
        activity_threshold, sum(active_subsystems_mask), length(all_subsystems));

%% Step 3: Heatmap of subsystem activity across stages

figure('Position', [100, 100, 1200, 800]);

% Normalize by row (each subsystem) to show relative changes
subsystem_normalized = subsystem_table_active{:,:} ./ max(subsystem_table_active{:,:}, [], 2);
subsystem_normalized(isnan(subsystem_normalized)) = 0;  % Handle division by zero

h1 = heatmap(stages, active_subsystems, subsystem_normalized);
h1.Title = 'Subsystem Activity Across Developmental Stages (Normalized)';
h1.XLabel = 'Stage';
h1.YLabel = 'Metabolic Subsystem';
h1.ColorLimits = [0 1];
h1.CellLabelColor = 'none';

saveas(gcf, 'Subsystem_heatmap_normalized.png');
saveas(gcf, 'Subsystem_heatmap_normalized.fig');

%% Step 4: Absolute flux heatmap

figure('Position', [100, 100, 1200, 800]);

h2 = heatmap(stages, active_subsystems, subsystem_table_active{:,:});
h2.Title = 'Absolute Subsystem Flux Across Developmental Stages';
h2.XLabel = 'Stage';
h2.YLabel = 'Metabolic Subsystem';
h2.Colormap = parula;
h2.CellLabelColor = 'none';

saveas(gcf, 'Subsystem_heatmap_absolute.png');
saveas(gcf, 'Subsystem_heatmap_absolute.fig');

%% ============= NEW: Step 4.5: Directionality heatmap for bidirectional pathways =============

% Find which bidirectional subsystems are in our active set (for later use)
bidirectional_in_active = {};
for i = 1:length(bidirectional_subsystems)
    % Case-insensitive partial matching
    matches = find(contains(active_subsystems, bidirectional_subsystems{i}, 'IgnoreCase', true));
    if ~isempty(matches)
        bidirectional_in_active{end+1} = active_subsystems{matches(1)};
    end
end

if ~isempty(bidirectional_in_active)
    figure('Position', [100, 100, 1000, 600]);
    
    % Extract directionality data for bidirectional subsystems
    bidir_indices = false(length(active_subsystems), 1);
    for i = 1:length(bidirectional_in_active)
        idx = find(strcmp(active_subsystems, bidirectional_in_active{i}));
        if ~isempty(idx)
            bidir_indices(idx) = true;
        end
    end
    
    bidir_directionality = subsystem_table_directionality{bidir_indices, :};
    bidir_names = active_subsystems(bidir_indices);
    
    h_dir = heatmap(stages, bidir_names, bidir_directionality);
    h_dir.Title = 'Flux Directionality in Bidirectional Pathways';
    h_dir.XLabel = 'Stage';
    h_dir.YLabel = 'Metabolic Subsystem';
    h_dir.Colormap = redblue(64);
    h_dir.ColorLimits = [-1 1];
    h_dir.CellLabelColor = 'none';
    
    saveas(gcf, 'Bidirectional_directionality_heatmap.png');
    saveas(gcf, 'Bidirectional_directionality_heatmap.fig');
end
% ==============================================================================================

%% Step 5: Compare S6 vs HI subsystems specifically

% Calculate fold changes S6 vs HI
s6_hi_ratio = subsystem_table_active.S6 ./ (subsystem_table_active.HI + 1e-6);  % Add small value to avoid division by zero
s6_hi_diff = subsystem_table_active.S6 - subsystem_table_active.HI;

% Create comparison table
s6_hi_comparison = table(active_subsystems, ...
                        subsystem_table_active.S6, ...
                        subsystem_table_active.HI, ...
                        s6_hi_diff, ...
                        s6_hi_ratio, ...
                        'VariableNames', {'Subsystem', 'S6_Flux', 'HI_Flux', 'Difference', 'Ratio'});

% Sort by absolute difference
s6_hi_comparison = sortrows(s6_hi_comparison, 'Difference', 'descend', 'MissingPlacement', 'last');

fprintf('\n=== Top 15 Subsystems: S6 Higher than HI ===\n');
disp(s6_hi_comparison(1:min(15, height(s6_hi_comparison)), :));

fprintf('\n=== Top 15 Subsystems: HI Higher than S6 ===\n');
s6_hi_comparison_reversed = sortrows(s6_hi_comparison, 'Difference', 'ascend');
disp(s6_hi_comparison_reversed(1:min(15, height(s6_hi_comparison_reversed)), :));

% Save comparison
writetable(s6_hi_comparison, 'S6_vs_HI_subsystem_comparison.csv');

%% ============= NEW: Step 5.5: Analyze bidirectional subsystems specifically =============

if ~isempty(bidirectional_in_active)
    fprintf('\n=== Bidirectional Pathway Analysis ===\n');
    fprintf('Found %d bidirectional subsystems in active set\n\n', length(bidirectional_in_active));
    
    % Create detailed table for bidirectional pathways
    bidir_analysis = table();
    
    for i = 1:length(bidirectional_in_active)
        subsys = bidirectional_in_active{i};
        subsys_idx = find(strcmp(active_subsystems, subsys));
        
        % Extract data
        abs_s6 = subsystem_table_active{subsys_idx, 'S6'};
        abs_hi = subsystem_table_active{subsys_idx, 'HI'};
        net_s6 = subsystem_table_net{subsys_idx, 'S6'};
        net_hi = subsystem_table_net{subsys_idx, 'HI'};
        
        % Calculate directionality
        dir_s6 = net_s6 / (abs_s6 + 1e-10);
        dir_hi = net_hi / (abs_hi + 1e-10);
        
        % Add to table
        bidir_analysis = [bidir_analysis; {
            subsys, abs_s6, net_s6, dir_s6, abs_hi, net_hi, dir_hi
        }];
    end
    
    bidir_analysis.Properties.VariableNames = {
        'Subsystem', 'S6_Absolute', 'S6_Net', 'S6_Directionality', ...
        'HI_Absolute', 'HI_Net', 'HI_Directionality'
    };
    
    fprintf('Bidirectional pathway flux analysis:\n');
    fprintf('(Directionality: +1 = fully forward, -1 = fully reverse, 0 = balanced)\n\n');
    disp(bidir_analysis);
    
    writetable(bidir_analysis, 'Bidirectional_subsystem_analysis.csv');
    
    % Visualize net flux for bidirectional pathways
    figure('Position', [100, 100, 1200, 600]);
    
    bidir_net_data = zeros(length(bidirectional_in_active), 3);
    for i = 1:length(bidirectional_in_active)
        subsys = bidirectional_in_active{i};
        subsys_idx = find(strcmp(active_subsystems, subsys));
        bidir_net_data(i, :) = subsystem_table_net{subsys_idx, :};
    end
    
    b = bar(bidir_net_data);
    b(1).FaceColor = [0.2 0.6 0.8];  % S6
    b(2).FaceColor = [0.6 0.4 0.7];  % PPARsim
    b(3).FaceColor = [0.8 0.2 0.2];  % HI
    
    set(gca, 'XTickLabel', bidirectional_in_active);
    xtickangle(45);
    ylabel('Net Flux (mmol/gDW/hr)');
    title('Net Flux Through Bidirectional Pathways');
    legend(stages, 'Location', 'best');
    grid on;
    
    % Add zero line
    hold on;
    plot(xlim, [0 0], 'k--', 'LineWidth', 1.5);
    hold off;
    
    saveas(gcf, 'Bidirectional_pathways_net_flux.png');
    saveas(gcf, 'Bidirectional_pathways_net_flux.fig');
end
% ==============================================================================================

%% Step 6: Bar plot of top differential subsystems

% Get top 20 most different subsystems
[~, top_diff_idx] = sort(abs(s6_hi_diff), 'descend');
top_n = min(20, length(top_diff_idx));
top_subsystems = active_subsystems(top_diff_idx(1:top_n));

% Extract data for these subsystems
top_subsys_data = [subsystem_table_active{top_diff_idx(1:top_n), 'S6'}, ...
                   subsystem_table_active{top_diff_idx(1:top_n), 'HI'}];

figure('Position', [100, 100, 1400, 800]);
b = barh(top_subsys_data);
b(1).FaceColor = [0.2 0.6 0.8];  % S6 color
b(2).FaceColor = [0.8 0.2 0.2];  % HI color
set(gca, 'YTickLabel', top_subsystems);
set(gca, 'YDir', 'reverse');  % Top subsystem at top
xlabel('Total Subsystem Flux (mmol/gDW/hr)');
ylabel('Metabolic Subsystem');
title('Top 20 Most Different Subsystems: S6 vs HI');
legend({'S6', 'HI'}, 'Location', 'best');
grid on;

saveas(gcf, 'Top_differential_subsystems_S6_HI.png');
saveas(gcf, 'Top_differential_subsystems_S6_HI.fig');

%% Step 7: Developmental progression for key subsystems

% Define key subsystems of interest
key_subsystems = {
    'Glycolysis/gluconeogenesis',
    'Citric acid cycle',
    'Oxidative phosphorylation',
    'Fatty acid oxidation',
    'Amino acid metabolism',
    'Pyruvate metabolism',
    'Pentose phosphate pathway'
};

% Find matches (case-insensitive, partial matching)
matched_subsystems = {};
for i = 1:length(key_subsystems)
    matches = find(contains(active_subsystems, key_subsystems{i}, 'IgnoreCase', true));
    if ~isempty(matches)
        matched_subsystems{end+1} = active_subsystems{matches(1)};
    else
        fprintf('Warning: Could not find subsystem matching "%s"\n', key_subsystems{i});
    end
end

if ~isempty(matched_subsystems)
    % Create line plot showing progression
    figure('Position', [100, 100, 1400, 600]);
    
    colors = lines(length(matched_subsystems));
    hold on;
    
    for i = 1:length(matched_subsystems)
        subsys = matched_subsystems{i};
        subsys_idx = find(strcmp(active_subsystems, subsys));
        
        if ~isempty(subsys_idx)
            flux_progression = subsystem_table_active{subsys_idx, :};
            plot(1:3, flux_progression, '-o', 'LineWidth', 2, ...
                 'MarkerSize', 8, 'Color', colors(i,:), ...
                 'DisplayName', subsys);
        end
    end
    
    xticks(1:3);
    xticklabels(stages);
    xlabel('Developmental Stage');
    ylabel('Subsystem Flux (mmol/gDW/hr)');
    title('Key Subsystem Activity Across Development');
    legend('Location', 'best');
    grid on;
    hold off;
    
    saveas(gcf, 'Key_subsystems_developmental_progression.png');
    saveas(gcf, 'Key_subsystems_developmental_progression.fig');
end

%% Step 8: PCA on subsystem profiles

% Perform PCA on subsystem data
[subsys_coeff, subsys_scores, subsys_latent, ~, subsys_explained] = pca(subsystem_table_active{:,:}');

figure('Position', [100, 100, 1000, 800]);

% Plot PC1 vs PC2
colors_stages = [
    0 0 1         % S6 - blue
    1 0 1         % PPARsim - magenta
    0 0 0         % HI - black
];

hold on;
for i = 1:length(stages)
    scatter(subsys_scores(i, 1), subsys_scores(i, 2), 150, ...
            colors_stages(i,:), 'filled', 'DisplayName', stages{i});
end

xlabel(sprintf('PC1 (%.1f%% variance)', subsys_explained(1)));
ylabel(sprintf('PC2 (%.1f%% variance)', subsys_explained(2)));
title('PCA of Subsystem Metabolic Profiles');
legend('Location', 'best');
grid on;
hold off;

saveas(gcf, 'Subsystem_PCA.png');
saveas(gcf, 'Subsystem_PCA.fig');

%% Step 9: Identify subsystems driving PC1 and PC2

% Find subsystems with highest loadings
[~, pc1_top_idx] = sort(abs(subsys_coeff(:, 1)), 'descend');
[~, pc2_top_idx] = sort(abs(subsys_coeff(:, 2)), 'descend');

fprintf('\n=== Top 10 Subsystems Driving PC1 ===\n');
for i = 1:min(10, length(pc1_top_idx))
    idx = pc1_top_idx(i);
    fprintf('%s: %.3f\n', active_subsystems{idx}, subsys_coeff(idx, 1));
end

fprintf('\n=== Top 10 Subsystems Driving PC2 ===\n');
for i = 1:min(10, length(pc2_top_idx))
    idx = pc2_top_idx(i);
    fprintf('%s: %.3f\n', active_subsystems{idx}, subsys_coeff(idx, 2));
end

%% ============= MODIFIED: Step 10: Create summary statistics table =============

summary_stats = table();
summary_stats.Subsystem = active_subsystems;
summary_stats.Mean_Flux = mean(subsystem_table_active{:,:}, 2);
summary_stats.Std_Flux = std(subsystem_table_active{:,:}, 0, 2);
summary_stats.Max_Flux = max(subsystem_table_active{:,:}, [], 2);
summary_stats.S6_vs_HI_Diff = s6_hi_diff;
summary_stats.S6_vs_HI_Ratio = s6_hi_ratio;

% NEW: Add net flux information
summary_stats.S6_Net = subsystem_table_net{active_subsystems_mask, 'S6'};
summary_stats.HI_Net = subsystem_table_net{active_subsystems_mask, 'HI'};

% NEW: Add directionality (useful to spot bidirectional pathways)
summary_stats.S6_Directionality = summary_stats.S6_Net ./ (subsystem_table_active.S6 + 1e-10);
summary_stats.HI_Directionality = summary_stats.HI_Net ./ (subsystem_table_active.HI + 1e-10);

% NEW: Flag bidirectional pathways (low directionality = bidirectional)
summary_stats.Is_Bidirectional = abs(summary_stats.S6_Directionality) < 0.7 | ...
                                  abs(summary_stats.HI_Directionality) < 0.7;

% Sort by mean flux
summary_stats = sortrows(summary_stats, 'Mean_Flux', 'descend');

fprintf('\n=== Top 20 Most Active Subsystems (by mean flux) ===\n');
disp(summary_stats(1:min(20, height(summary_stats)), :));

writetable(summary_stats, 'Subsystem_summary_statistics.csv');
% ====================================================================================

%% Step 11: Clustered heatmap for better pattern visualization

figure('Position', [100, 100, 1400, 1000]);

% Use clustergram for hierarchical clustering
cg = clustergram(subsystem_table_active{:,:}, ...
                'RowLabels', active_subsystems, ...
                'ColumnLabels', stages, ...
                'Colormap', parula, ...
                'DisplayRange', max(subsystem_table_active{:,:}(:)), ...
                'Standardize', 'row');  % Standardize by row to see patterns

% Note: clustergram creates its own figure, can't use saveas directly
% To save, use: print(gcf, 'Subsystem_clustergram.png', '-dpng', '-r300');

fprintf('\n=== Subsystem analysis complete ===\n');
fprintf('Generated figures:\n');
fprintf('  - Subsystem_heatmap_normalized.png\n');
fprintf('  - Subsystem_heatmap_absolute.png\n');
fprintf('  - Bidirectional_directionality_heatmap.png (NEW)\n');
fprintf('  - Top_differential_subsystems_S6_HI.png\n');
fprintf('  - Bidirectional_pathways_net_flux.png (NEW)\n');
fprintf('  - Key_subsystems_developmental_progression.png\n');
fprintf('  - Subsystem_PCA.png\n');
fprintf('\nGenerated data files:\n');
fprintf('  - S6_vs_HI_subsystem_comparison.csv\n');
fprintf('  - Bidirectional_subsystem_analysis.csv (NEW)\n');
fprintf('  - Subsystem_summary_statistics.csv\n');

%% ============= NEW: Helper function for red-blue colormap =============
function c = redblue(m)
    % Red-white-blue colormap for directionality visualization
    if nargin < 1, m = 64; end
    
    if mod(m,2) == 0
        m1 = m/2;
        r = [(0:m1-1)'/max(m1-1,1); ones(m1,1)];
        g = [(0:m1-1)'/max(m1-1,1); (m1-1:-1:0)'/max(m1-1,1)];
        b = [ones(m1,1); (m1-1:-1:0)'/max(m1-1,1)];
    else
        m1 = floor(m/2);
        r = [(0:m1)'/max(m1,1); ones(m1,1)];
        g = [(0:m1)'/max(m1,1); (m1:-1:0)'/max(m1,1)];
        b = [ones(m1+1,1); (m1-1:-1:0)'/max(m1,1)];
    end
    
    c = [r g b];
end
% ========================================================================