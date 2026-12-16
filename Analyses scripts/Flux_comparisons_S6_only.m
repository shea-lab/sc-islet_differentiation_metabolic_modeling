%% Subsystem-level Flux Analysis and Visualization
% Compare metabolic subsystems between different developmental stages

%% Step 1: Extract subsystem information and calculate total flux per subsystem

% Get unique subsystems
all_subsystems = unique(vertcat(model0.subSystems{:}));
fprintf('Found %d unique subsystems in model\n', length(all_subsystems));

% Initialize storage for subsystem fluxes
subsystem_flux = struct();
stages = {'S6g', 'S6b', 'HI'};
flux_arrays = {fluxr16g, fluxr16b, fluxr1hi};

% Calculate total absolute flux for each subsystem in each stage
for stage_idx = 1:length(stages)
    stage = stages{stage_idx};
    flux = flux_arrays{stage_idx};
    
    subsystem_totals = zeros(length(all_subsystems), 1);
    
    for i = 1:length(all_subsystems)
        subsys = all_subsystems{i};
        
        % Find reactions in this subsystem
        rxn_in_subsys = false(length(model0.rxns), 1);
        for j = 1:length(model0.rxns)
            if any(strcmp(model0.subSystems{j}, subsys))
                rxn_in_subsys(j) = true;
            end
        end
        
        % Sum absolute flux for this subsystem
        subsystem_totals(i) = sum(abs(flux(rxn_in_subsys)));
    end
    
    subsystem_flux.(stage) = subsystem_totals;
end

% Create table
subsystem_table = array2table([subsystem_flux.S6g, subsystem_flux.S6b, subsystem_flux.HI], ...
                              'VariableNames', stages, ...
                              'RowNames', all_subsystems);

fprintf('\nSubsystem flux table created\n');

%% Step 2: Filter for active subsystems (remove zero/near-zero activity)

% Calculate max flux across all stages for each subsystem
max_flux_per_subsystem = max(subsystem_table{:,:}, [], 2);

% Keep subsystems with meaningful activity (threshold: 0.1 mmol/gDW/hr total)
activity_threshold = 0.1;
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
%h1.Colormap = default;
h1.ColorLimits = [0 1];
h1.CellLabelColor = 'none';

subsystem_comparison = [table(active_subsystems, 'VariableNames', ...
    {'Subsystem'}), array2table(subsystem_normalized, 'VariableNames', stages)];

writetable(subsystem_comparison, 'output/S6gb_subsystem_comparisons_iHuman_atpc100.csv');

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

%% ===== S6 good vs bad: same pipeline as the stage analysis =====
stagesE = {'S6g','S6b','HI'};
FallE   = cell2mat({fluxr16g, fluxr16b, fluxr1hi});
iHI_E = 3;  iC_E = [1 2];
slog = @(x) sign(x).*log1p(abs(x));

VE = struct();
VE.A_abs = Msub' * abs(FallE);
useSubE  = ~cellfun(@isempty, all_subsystems) & max(VE.A_abs,[],2) > activity_threshold;
VE.B_frac      = VE.A_abs ./ sum(abs(FallE),1);
VE.C_frac_noTr = (Msub(~isTr,:)' * abs(FallE(~isTr,:))) ./ sum(abs(FallE(~isTr,:)),1);
VE.F_rowmax    = VE.A_abs ./ max(VE.A_abs,[],2);  VE.F_rowmax(isnan(VE.F_rowmax)) = 0;
fprintf('Subsystems included: %d\n', sum(useSubE));

vsel = {'A_abs','B_frac','C_frac_noTr','F_rowmax'};
rows = {};
for v = 1:numel(vsel)
    X = VE.(vsel{v})(useSubE,:);  r = X(:,iHI_E);
    for k = iC_E
        x = X(:,k);  nz = (x~=0)|(r~=0);
        rows(end+1,:) = {vsel{v}, stagesE{k}, norm(x-r), norm(slog(x)-slog(r)), ...
            1 - dot(x,r)/(norm(x)*norm(r)), corr(x(nz), r(nz), 'Type','Spearman')}; %#ok<SAGROW>
    end
end
SubGB = cell2table(rows,'VariableNames',{'Variant','Condition','Euclid','Euclid_slog','Cosine_dist','Spearman_rho'});
disp(SubGB)
writetable(SubGB,'output/S6gb_subsystem_metrics_by_variant.csv');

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
            plot(1:8, flux_progression, '-o', 'LineWidth', 2, ...
                 'MarkerSize', 8, 'Color', colors(i,:), ...
                 'DisplayName', subsys);
        end
    end
    
    xticks(1:8);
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
    0 0 1;         % S6g - blue
    1 0 0;         % S6b - red
    0 0 0          % HI - black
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

PCA_stages_subSystems = table(subsys_scores(:, 1), subsys_scores(:, 2), 'RowNames', {'S6g', 'S6b', 'HI'});
PCA_explained_subSystems = table(subsys_explained(1:2), 'RowNames', {'PC1', 'PC2'});
excelfile = 'output/RECON1_PCA_6gb_subsystems.xlsx';
writetable(PCA_stages_subSystems, excelfile, 'Sheet', 'Sheet1', 'WriteRowNames', true);
writetable(PCA_explained_subSystems, excelfile, 'Sheet', 'Sheet2', 'WriteRowNames', true);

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

%% Step 10: Create summary statistics table

summary_stats = table();
summary_stats.Subsystem = active_subsystems;
summary_stats.Mean_Flux = mean(subsystem_table_active{:,:}, 2);
summary_stats.Std_Flux = std(subsystem_table_active{:,:}, 0, 2);
summary_stats.Max_Flux = max(subsystem_table_active{:,:}, [], 2);
summary_stats.S6_vs_HI_Diff = s6_hi_diff;
summary_stats.S6_vs_HI_Ratio = s6_hi_ratio;

% Sort by mean flux
summary_stats = sortrows(summary_stats, 'Mean_Flux', 'descend');

fprintf('\n=== Top 20 Most Active Subsystems (by mean flux) ===\n');
disp(summary_stats(1:min(20, height(summary_stats)), :));

writetable(summary_stats, 'Subsystem_summary_statistics.csv');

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
fprintf('  - Top_differential_subsystems_S6_HI.png\n');
fprintf('  - Key_subsystems_developmental_progression.png\n');
fprintf('  - Subsystem_PCA.png\n');
fprintf('\nGenerated data files:\n');
fprintf('  - S6_vs_HI_subsystem_comparison.csv\n');
fprintf('  - Subsystem_summary_statistics.csv\n');