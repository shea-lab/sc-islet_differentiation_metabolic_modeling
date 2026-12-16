function [flux, onR, offR, nUpG, nDownG] = runGroup(T, model0, recongeneids, log2FC_t, u_kappa, u_rho, minfluxflag)
    ids = table2array(T(:,1));
    T = T(ismember(ids, recongeneids), :);
    [offG,kG] = process_downregulated_genes(T, recongeneids, model0, log2FC_t);
    [onG, rG] = process_upregulated_genes(T, recongeneids, model0, log2FC_t);
    nUpG = numel(onG);  nDownG = numel(offG);       % genes that survive BOTH thresholds
    [onR,~]  = mapGenesToReactions(model0, onG,  rG,      'min');
    [offR,~] = mapGenesToReactions(model0, offG, abs(kG), 'min');
    flux = constrain_flux_regulation_inconsistencies_V2(model0, onR, offR, ...
        u_kappa, u_rho, [],[],[], minfluxflag);
end