function [fOn, fOff, aOn, aOff, sOn, sOff] = perturbFlux(model0, onR, offR, rxnIdx, kappa, rho, minfluxflag)
    n = numel(model0.rxns);  k = numel(rxnIdx);
    if ~iscell(onR),  onR  = cell(0,1); end            % handles onblank = []
    if ~iscell(offR), offR = cell(0,1); end
    onR = onR(:);  offR = offR(:);
    fOn = nan(n,k);  fOff = nan(n,k);
    aOn = nan(1,k);  aOff = nan(1,k);  sOn = nan(1,k);  sOff = nan(1,k);
    rx = model0.rxns;
    parfor q = 1:k
        r = rx{rxnIdx(q)};
        try   % forced ON: add to ON list, remove from OFF list
            [f,g,so] = constrain_flux_regulation_inconsistencies_V2(model0, ...
                union(onR,{r},'stable'), setdiff(offR,{r},'stable'), kappa, rho, [],[],1, minfluxflag);
            fOn(:,q) = f;  aOn(q) = g;  sOn(q) = so;
        catch
        end
        try   % forced OFF: add to OFF list, remove from ON list
            [f,g,so] = constrain_flux_regulation_inconsistencies_V2(model0, ...
                setdiff(onR,{r},'stable'), union(offR,{r},'stable'), kappa, rho, [],[],1, minfluxflag);
            fOff(:,q) = f;  aOff(q) = g;  sOff(q) = so;
        catch
        end
    end
end