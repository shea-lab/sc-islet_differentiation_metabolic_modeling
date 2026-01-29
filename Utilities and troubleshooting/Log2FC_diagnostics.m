%% Diagnostic: Check if raw log2FC is causing problems

fprintf('=== WEIGHT DIAGNOSTICS ===\n');

% Check ranges
fprintf('rho (ON weights):\n');
fprintf('  Min: %.2f, Max: %.2f\n', min(rhoS6), max(rhoS6));
fprintf('  Mean: %.2f, Median: %.2f\n', mean(rhoS6), median(rhoS6));
fprintf('  Range ratio: %.0f:1\n', max(rhoS6)/min(rhoS6));

fprintf('\nkappa (OFF weights):\n');
fprintf('  Min: %.2f, Max: %.2f\n', min(kappaS6), max(kappaS6));
fprintf('  Mean: %.2f, Median: %.2f\n', mean(kappaS6), median(kappaS6));
fprintf('  Range ratio: %.0f:1\n', max(kappaS6)/min(kappaS6));

% Estimate objective contributions
fprintf('\n=== OBJECTIVE FUNCTION BALANCE ===\n');
typical_flux = 100;  % Typical flux magnitude

on_contribution_min = min(rhoS6) * 1;  % binary × rho
on_contribution_max = max(rhoS6) * 1;
off_contribution_min = min(kappaS6) * typical_flux;
off_contribution_max = max(kappaS6) * typical_flux;

fprintf('ON term range: [%.1f, %.1f]\n', on_contribution_min, on_contribution_max);
fprintf('OFF term range: [%.1f, %.1f]\n', off_contribution_min, off_contribution_max);
fprintf('OFF/ON ratio: %.0f:1 to %.0f:1\n', ...
    off_contribution_min/on_contribution_max, ...
    off_contribution_max/on_contribution_min);

if off_contribution_max / on_contribution_max > 100
    fprintf('\n⚠️  WARNING: OFF penalties are 100+ times larger than ON rewards!\n');
    fprintf('   Your ON constraints are being overwhelmed.\n');
    fprintf('   RECOMMENDATION: Normalize weights.\n');
end

fprintf('===========================\n\n');
