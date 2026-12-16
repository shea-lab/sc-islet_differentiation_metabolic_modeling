%% Script to perform flux variability analysis (FVA)
% Run the main scripts first, then run this to perform FVA
% [fluxstate_uncon, fluxstate_gurobi, grate, geneko_flux, rxnko_growthrate, solverobj, fva_rxn_min, fva_rxn_max, model_out] 
% = constrain_flux_regulation_FVA(model1,onreactions,offreactions,kappa,rho,epsilon,mode,genedelflag,rxndelflag,epsilon2,minfluxflag,FVAflag,CFR_model,extra_weight)
FVAflag = 1;
minfluxflag2 = 0;
%S6 all 
[~, fluxr16a_FVA, growthr16a_FVA, ~, ~, objectiver16a_FVA, FVA_16a_min, FVA_16a_max, ~] = constrain_flux_regulation_FVA(model0,... 
    onreactionsS6_r, offreactionsS6_r, u_kappa, u_rho, [], [], [], [], [], minfluxflag2, FVAflag, [], []); %This one works now, seems like the softer constraints for off is better

%S6 good 
[fluxr16g, growthr16g, objectiver16g, inconsistencies6g, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6g_r, offreactionsS6g_r, u_kappa, u_rho, [],[],[], minfluxflag); 

%S6 bad 
[fluxr16b, growthr16b, objectiver16b, inconsistencies6b, modelpost] = constrain_flux_regulation_inconsistencies_V2(model0,... 
    onreactionsS6b_r, offreactionsS6b_r, u_kappa, u_rho, [],[],[], minfluxflag); 

%HI
[~, fluxr1hi_FVA, growthr1hi_FVA, ~, ~, objectiver1hi_FVA, FVA_hi_min, FVA_hi_max, ~] = constrain_flux_regulation_FVA(model0,... 
    onblank, offblank, kappahi, rhohi, [], [], [], [], [], minfluxflag2, FVAflag, [], []); %This one works now, seems like the softer constraints for off is better
