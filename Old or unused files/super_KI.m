%% Identify KIs that improve multiple target reactions simultaneously

fprintf('\n=== Multi-Reaction "Super KI" Analysis ===\n');

% Calculate metrics (all vectorized - no loops!)
avg_improvement_per_ki = mean(reaction_improvements, 1)';
num_improved_rxns = sum(reaction_improvements > 0, 1)';
max_single_improvement = max(reaction_improvements, [], 1)';
composite_scores = avg_improvement_per_ki .* num_improved_rxns;

% Create table in one shot
ki_scores = table(offreactionsS6, avg_improvement_per_ki, num_improved_rxns, ...
                  max_single_improvement, composite_scores, ...
                  'VariableNames', {'Gene', 'Avg_Improvement', 'Num_Reactions_Improved', ...
                                   'Max_Single_Improvement', 'Composite_Score'});

% Sort by composite score
ki_scores = sortrows(ki_scores, 'Composite_Score', 'descend');

fprintf('Top 20 KIs by multi-reaction improvement:\n');
disp(ki_scores(1:min(20, height(ki_scores)), :));

writetable(ki_scores, 'KI_multi_reaction_scores.csv');