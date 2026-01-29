%% Run this for the WY treatment
flux_array = table2array(fluxtab);   % rows: reactions, columns: conditions
std_vec = std(flux_array, 0, 2);     % standard deviation across conditions (for each reaction)

n_reactions = size(flux_array, 1);
n_top = ceil(0.2 * n_reactions);     % number to select (20%)
[~, sort_idx] = sort(std_vec, 'descend'); 
top_idx = sort_idx(1:n_top);         % indices of top reactions

flux_top20 = flux_array(top_idx, :);   % select rows (reactions), keep all columns (conditions)

[fluxcoeff_t20, fluxscores_t20, ~, ~, explained_t20] = pca(flux_top20);
comp1scores = fluxcoeff_t20(:,1);
comp2scores = fluxcoeff_t20(:,2); 

colors = [
    1 0 1
    0 1 1
    0 0 0
    ];
labels = {'S6','PPAR sim','HI'};

figure(1)
hold on
for i = 1:numel(labels)
    scatter(comp1scores(i), comp2scores(i), 100, colors(i,:), 'filled')
end
legend(labels)
title('PCA using Top 20% Most Variable Reactions')
xlabel('PC1')
ylabel('PC2')
hold off

%% Run this for the WY simulation

flux_array = table2array(fluxtab_b);   % rows: reactions, columns: conditions
std_vec = std(flux_array, 0, 2);     % standard deviation across conditions (for each reaction)

n_reactions = size(flux_array, 1);
n_top = ceil(0.2 * n_reactions);     % number to select (20%)
[~, sort_idx] = sort(std_vec, 'descend'); 
top_idx = sort_idx(1:n_top);         % indices of top reactions

flux_top20 = flux_array(top_idx, :);   % select rows (reactions), keep all columns (conditions)

[fluxcoeff_t20, fluxscores_t20, ~, ~, explained_t20] = pca(flux_top20);
comp1scores = fluxcoeff_t20(:,1);
comp2scores = fluxcoeff_t20(:,2); 

colors = [
    1 0 1
    0 1 1
    0 0 0
    ];
labels = {'S6_base','S6 PPAR sim','HI'};

figure(1)
hold on
for i = 1:numel(labels)
    scatter(comp1scores(i), comp2scores(i), 100, colors(i,:), 'filled')
end
legend(labels)
title('PCA using Top 20% Most Variable Reactions')
xlabel('PC1')
ylabel('PC2')
hold off