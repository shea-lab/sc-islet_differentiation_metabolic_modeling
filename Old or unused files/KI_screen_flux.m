function [fluxKI, growthKI, objectiveKI] = KI_screen_flux(model0, offreactions, onreactions, kappa, rho, minfluxflag)
% This function performs a loop to screen knock in or rescue of genes in
% your downregulated gene list. Your fluxes will be located in fluxKI,
% where each column is a single gene knock in, and each row is a reaction.
% Will need to input the model, list of off and on genes, kappa, rho, and
% the minflux flag.


fprintf('Running knock-in screen for %d OFF reactions...\n', length(offreactions));

% Pre-allocate results (OUTSIDE loop)
fluxKI = zeros(length(model0.rxns), length(offreactions));
growthKI = zeros(length(offreactions), 1);
objectiveKI = zeros(length(offreactions), 1);

% Preconvert on reactions outside of loop, since they're not changing
[onreactions_r, rho_r] = mapGenesToReactions(model0, onreactions, rho, 'min');

% Run KI for each OFF reaction. Use parallel computing if possible
parfor i = 1:length(offreactions) %change to 'for' if necessary
    
    fprintf('  Progress: %d/%d\n', i, length(offreactions));
 
    
    % Create modified constraints: remove i-th reaction from OFF list
    offKI = offreactions;
    offKI(i) = [];
    
    kappaKI = kappa;
    kappaKI(i) = [];  % ← FIX: Also remove from kappa
    
    % Convert the offreaction genes to actual reactions
    [offKI6_r, kappaKI6_r] = mapGenesToReactions(model0, offKI, abs(kappaKI), 'min');

    % Run with modified constraints
    [fluxKI(:,i), growthKI(i), objectiveKI(i),~,~] = constrain_flux_regulation_inconsistencies_V2(model0,...
        onreactions_r, offKI6_r, kappaKI6_r, rho_r, [], [], [], minfluxflag);
end

end