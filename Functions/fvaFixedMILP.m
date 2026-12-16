function [mn, mx, info] = fvaFixedMILP(model0, onR, offR, kappa, rho, minfluxflag, tol)
    params.outputflag = 0;
    [~,~,objval,~,gm] = constrain_flux_regulation_inconsistencies_V2(model0, onR, offR, ...
        kappa, rho, [],[],[], minfluxflag);
    sol = gurobi(gm, params);                         % re-solve to get the full vector, incl. binaries
    assert(strcmp(sol.status,'OPTIMAL'), 'MILP status: %s', sol.status);
    assert(abs(sol.objval-objval) < 1e-6*max(1,abs(objval)), 'Re-solve objective differs');

    nCols = numel(gm.lb);  n = numel(model0.rxns);
    isB = (gm.vtype == 'B');
    lp = gm;
    lp.lb(isB) = round(sol.x(isB));  lp.ub(isB) = round(sol.x(isB));   % fix the ON/OFF pattern
    lp.vtype = repmat('C', nCols, 1);

    objRow = sparse(gm.obj(:)');                      % require full objective >= optimum - tol
    lp.A     = [gm.A; objRow];
    lp.rhs   = [gm.rhs(:); sol.objval - tol*max(1,abs(sol.objval))];
    lp.sense = [gm.sense(:); '>'];

    mn = nan(n,1);  mx = nan(n,1);
    for i = 1:n
        lp.obj = zeros(nCols,1);  lp.obj(i) = 1;
        lp.modelsense = 'max';  s = gurobi(lp, params);
        if strcmp(s.status,'OPTIMAL'), mx(i) = s.x(i); end
        lp.modelsense = 'min';  s = gurobi(lp, params);
        if strcmp(s.status,'OPTIMAL'), mn(i) = s.x(i); end
    end
    info = struct('objval',objval,'nBinaryFixed',sum(isB),'tol',tol, ...
                  'nNaN',sum(isnan(mn)|isnan(mx)), ...
                  'xPFBA',sol.x(1:n));
end