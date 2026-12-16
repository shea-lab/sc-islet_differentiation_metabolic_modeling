%% FVA on S6
% Initialize output arrays
maxflux_rxn = zeros(length(model0.rxns), 1);
minflux_rxn = zeros(length(model0.rxns), 1);

parfor i = 1:length(model0.rxns) % this can be model.rxns if you are doing all rxns in recon
    fprintf('###############################Performing FBA %d of %d \n', i, length(model0.rxns));

% MAXIMIZE
model21 = model0;
model21.lb(find(model0.c)) = growthr16a(1);  % update the lower bound of biomass
model21.ub(find(model0.c)) = growthr16a(1);  % update the upper bound of biomass
model21.c = zeros(size(model0.c));  % Clear objective first
model21.c(i) = 1;  % maximize each reaction; if 'allreactions' list is different from model.rxns, then 'i' needs to correspond to the position of the reaction of the model
[fluxstate_t, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(model21,... 
    onreactionsS6_r, offreactionsS6_r, u_kappa, u_rho, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better
maxflux_rxn(i,1)  = fluxstate_t(i); % repeat above code for minimize

% MINIMIZE
model21 = model0;
model21.lb(find(model0.c)) = growthr16a(1);
model21.ub(find(model0.c)) = growthr16a(1);  % update the lower bound of biomass
model21.c = zeros(size(model0.c));  % Clear objective first
model21.c(i) = -1;   % minimize
[fluxstate_t1, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(model21,... 
    onreactionsS6_r, offreactionsS6_r, u_kappa, u_rho, [],[],[], minfluxflag); %This one works now, seems like the softer constraints for off is better
minflux_rxn(i,1)  = fluxstate_t1(i);
end 

FVA_stages = table(model0.rxns, model0.subSystems, fluxr16a, maxflux_rxn, minflux_rxn, 'VariableNames', {'Rxn', 'Subsystem','flux', 'max', 'min'});
writetable(FVA_stages, 'output/FVA_s6.csv');

%% FVA on HI
% Initialize output arrays
maxfluxHI_rxn = zeros(length(model0.rxns), 1);
minfluxHI_rxn = zeros(length(model0.rxns), 1);

parfor i = 1:length(model0.rxns) % this can be model.rxns if you are doing all rxns in recon
    fprintf('###############################Performing FBA %d of %d \n', i, length(model0.rxns));

% MAXIMIZE
model21 = model0;
model21.lb(find(model0.c)) = growthr1hi(1);  % update the lower bound of biomass
model21.ub(find(model0.c)) = growthr1hi(1);  % update the upper bound of biomass
model21.c = zeros(size(model0.c));  % Clear objective first
model21.c(i) = 1;  % maximize each reaction; if 'allreactions' list is different from model.rxns, then 'i' needs to correspond to the position of the reaction of the model
[fluxstate_t, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(model21,... 
    onblank, offblank, kappahi, rhohi, [],[],[],minfluxflag); 
maxfluxHI_rxn(i,1)  = fluxstate_t(i); % repeat above code for minimize

% MINIMIZE
model21 = model0;
model21.lb(find(model0.c)) = growthr1hi(1);
model21.ub(find(model0.c)) = growthr1hi(1);  % update the lower bound of biomass
model21.c = zeros(size(model0.c));  % Clear objective first
model21.c(i) = -1;   % minimize
[fluxstate_t1, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(model21,... 
    onblank, offblank, kappahi, rhohi, [],[],[],minfluxflag); 
minfluxHI_rxn(i,1)  = fluxstate_t1(i);
end 

FVA_hi = table(model0.rxns, model0.subSystems, fluxr1hi, maxfluxHI_rxn, minfluxHI_rxn, 'VariableNames', {'Rxn', 'Subsystem','flux', 'max', 'min'});
writetable(FVA_hi, 'output/FVA_hi.csv');

%% FVA on S6g
% Initialize output arrays
maxfluxS6g_rxn = zeros(length(model0.rxns), 1);
minfluxS6g_rxn = zeros(length(model0.rxns), 1);

parfor i = 1:length(model0.rxns) % this can be model.rxns if you are doing all rxns in recon
    fprintf('###############################Performing FBA %d of %d \n', i, length(model0.rxns));

% MAXIMIZE
model21 = model0;
model21.lb(find(model0.c)) = growthr16g(1);  % update the lower bound of biomass
model21.ub(find(model0.c)) = growthr16g(1);  % update the upper bound of biomass
model21.c = zeros(size(model0.c));  % Clear objective first
model21.c(i) = 1;  % maximize each reaction; if 'allreactions' list is different from model.rxns, then 'i' needs to correspond to the position of the reaction of the model
[fluxstate_t, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(model21,... 
    onreactionsS6g_r, offreactionsS6g_r, u_kappa, u_rho, [],[],[], minfluxflag); 
maxfluxS6g_rxn(i,1)  = fluxstate_t(i); % repeat above code for minimize

% MINIMIZE
model21 = model0;
model21.lb(find(model0.c)) = growthr16g(1);
model21.ub(find(model0.c)) = growthr16g(1);  % update the lower bound of biomass
model21.c = zeros(size(model0.c));  % Clear objective first
model21.c(i) = -1;   % minimize
[fluxstate_t1, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(model21,... 
    onreactionsS6g_r, offreactionsS6g_r, u_kappa, u_rho, [],[],[], minfluxflag); 
minfluxS6g_rxn(i,1)  = fluxstate_t1(i);
end 

FVA_6g = table(model0.rxns, model0.subSystems, fluxr16g, maxfluxS6g_rxn, minfluxS6g_rxn, 'VariableNames', {'Rxn', 'Subsystem','flux', 'max', 'min'});
writetable(FVA_6g, 'output/FVA_6g.csv');

%% FVA on S6b
% Initialize output arrays
maxfluxS6b_rxn = zeros(length(model0.rxns), 1);
minfluxS6b_rxn = zeros(length(model0.rxns), 1);

parfor i = 1:length(model0.rxns) % this can be model.rxns if you are doing all rxns in recon
    fprintf('###############################Performing FBA %d of %d \n', i, length(model0.rxns));

% MAXIMIZE
model21 = model0;
model21.lb(find(model0.c)) = growthr16b(1);  % update the lower bound of biomass
model21.ub(find(model0.c)) = growthr16b(1);  % update the upper bound of biomass
model21.c = zeros(size(model0.c));  % Clear objective first
model21.c(i) = 1;  % maximize each reaction; if 'allreactions' list is different from model.rxns, then 'i' needs to correspond to the position of the reaction of the model
[fluxstate_t, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(model21,... 
    onreactionsS6b_r, offreactionsS6b_r, u_kappa, u_rho, [],[],[], minfluxflag); 
maxfluxS6b_rxn(i,1)  = fluxstate_t(i); % repeat above code for minimize

% MINIMIZE
model21 = model0;
model21.lb(find(model0.c)) = growthr16b(1);
model21.ub(find(model0.c)) = growthr16b(1);  % update the lower bound of biomass
model21.c = zeros(size(model0.c));  % Clear objective first
model21.c(i) = -1;   % minimize
[fluxstate_t1, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(model21,... 
    onreactionsS6b_r, offreactionsS6b_r, u_kappa, u_rho, [],[],[], minfluxflag); 
minfluxS6b_rxn(i,1)  = fluxstate_t1(i);
end 

FVA_6b = table(model0.rxns, model0.subSystems, fluxr16b, maxfluxS6b_rxn, minfluxS6b_rxn, 'VariableNames', {'Rxn', 'Subsystem','flux', 'max', 'min'});
writetable(FVA_6b, 'output/FVA_6b.csv');

%% FVA on Veh
% Initialize output arrays
maxfluxveh_rxn = zeros(length(model0.rxns), 1);
minfluxveh_rxn = zeros(length(model0.rxns), 1);

parfor i = 1:length(model0.rxns) % this can be model.rxns if you are doing all rxns in recon
    fprintf('###############################Performing FBA %d of %d \n', i, length(model0.rxns));

% MAXIMIZE
model21 = model0;
model21.lb(find(model0.c)) = growthr16Veh(1);  % update the lower bound of biomass
model21.ub(find(model0.c)) = growthr16Veh(1);  % update the upper bound of biomass
model21.c = zeros(size(model0.c));  % Clear objective first
model21.c(i) = 1;  % maximize each reaction; if 'allreactions' list is different from model.rxns, then 'i' needs to correspond to the position of the reaction of the model
[fluxstate_t, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(model21,... 
    onreactionsS6_Veh_r, offreactionsS6_Veh_r, kappa_uni, rho_uni, [],[],[], minfluxflag); 
maxfluxveh_rxn(i,1)  = fluxstate_t(i); % repeat above code for minimize

% MINIMIZE
model21 = model0;
model21.lb(find(model0.c)) = growthr16Veh(1);
model21.ub(find(model0.c)) = growthr16Veh(1);  % update the lower bound of biomass
model21.c = zeros(size(model0.c));  % Clear objective first
model21.c(i) = -1;   % minimize
[fluxstate_t1, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(model21,... 
    onreactionsS6_Veh_r, offreactionsS6_Veh_r, kappa_uni, rho_uni, [],[],[], minfluxflag); 
minfluxveh_rxn(i,1)  = fluxstate_t1(i);
end 

FVA_veh = table(model0.rxns, model0.subSystems, fluxr16Veh, maxfluxveh_rxn, minfluxveh_rxn, 'VariableNames', {'Rxn', 'Subsystem','flux', 'max', 'min'});
writetable(FVA_veh, 'output/FVA_veh.csv');

%% FVA on WY
% Initialize output arrays
maxfluxwy_rxn = zeros(length(model0.rxns), 1);
minfluxwy_rxn = zeros(length(model0.rxns), 1);

parfor i = 1:length(model0.rxns) % this can be model.rxns if you are doing all rxns in recon
    fprintf('###############################Performing FBA %d of %d \n', i, length(model0.rxns));

% MAXIMIZE
model21 = model0;
model21.lb(find(model0.c)) = growthr16WY(1);  % update the lower bound of biomass
model21.ub(find(model0.c)) = growthr16WY(1);  % update the upper bound of biomass
model21.c = zeros(size(model0.c));  % Clear objective first
model21.c(i) = 1;  % maximize each reaction; if 'allreactions' list is different from model.rxns, then 'i' needs to correspond to the position of the reaction of the model
[fluxstate_t, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(model21,... 
    onreactionsS6_WY_r, offreactionsS6_WY_r, kappa_uni, rho_uni, [],[],[], minfluxflag); 
maxfluxwy_rxn(i,1)  = fluxstate_t(i); % repeat above code for minimize

% MINIMIZE
model21 = model0;
model21.lb(find(model0.c)) = growthr16WY(1);
model21.ub(find(model0.c)) = growthr16WY(1);  % update the lower bound of biomass
model21.c = zeros(size(model0.c));  % Clear objective first
model21.c(i) = -1;   % minimize
[fluxstate_t1, ~, ~, ~, ~] = constrain_flux_regulation_inconsistencies_V2(model21,... 
    onreactionsS6_WY_r, offreactionsS6_WY_r, kappa_uni, rho_uni, [],[],[], minfluxflag); 
minfluxwy_rxn(i,1)  = fluxstate_t1(i);
end 

FVA_wy = table(model0.rxns, model0.subSystems, fluxr16WY, maxfluxwy_rxn, minfluxwy_rxn, 'VariableNames', {'Rxn', 'Subsystem','flux', 'max', 'min'});
writetable(FVA_wy, 'output/FVA_wy.csv');