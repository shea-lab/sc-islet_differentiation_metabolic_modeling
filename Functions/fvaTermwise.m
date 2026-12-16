function [mn, mx, info] = fvaTermwise(model0, onR, offR, kappa, rho, minfluxflag, delta)
    pM.outputflag = 0;  pM.MIPGap = 0;  pM.IntFeasTol = 1e-9;
    pL.outputflag = 0;  pL.FeasibilityTol = 1e-8;  pL.OptimalityTol = 1e-8;  pL.NumericFocus = 1;

    [~,~,~,~,gm] = constrain_flux_regulation_inconsistencies_V2(model0, onR, offR, kappa, rho, [],[],[], minfluxflag);
    sol = gurobi(gm, pM);  assert(strcmp(sol.status,'OPTIMAL'), 'MILP: %s', sol.status);

    n = numel(model0.rxns);  nCols = numel(gm.lb);  objIdx = find(model0.c);
    isB = (gm.vtype == 'B');
    nOff = numel(offR);                                   % OFF-list entries (kappa = 1e-3)
    s0 = n + 2*numel(onR);                                % last binary column
    offCols = (s0+1):(s0 + 2*nOff);                       % OFF-list slacks
    parCols = (s0 + 2*nOff + 1):nCols;                    % parsimony slacks
    assert(numel(parCols) == 2*(n - nOff), 'Column layout differs from assumption');

    lp = gm;  lp.vtype = repmat('C', nCols, 1);
    lp.lb(isB) = sol.x(isB);  lp.ub(isB) = sol.x(isB);    % fix ON/OFF pattern exactly

    lp.modelsense = 'max';  r0 = gurobi(lp, pL);          % reference LP optimum
    assert(strcmp(r0.status,'OPTIMAL'), 'LP: %s', r0.status);
    offVec = zeros(1,nCols);  offVec(offCols) = -gm.obj(offCols);
    parVec = zeros(1,nCols);  parVec(parCols) = -gm.obj(parCols);
    ATP0 = r0.x(objIdx);  OFF0 = offVec*r0.x;  PAR0 = parVec*r0.x;

    atpRow = sparse(1,nCols);  atpRow(objIdx) = 1;
    lp.A     = [gm.A; atpRow; sparse(offVec); sparse(parVec)];
    lp.rhs   = [gm.rhs(:); (1-delta)*ATP0; (1+delta)*OFF0 + 1e-6; (1+delta)*PAR0 + 1e-6];
    lp.sense = [gm.sense(:); '>'; '<'; '<'];

    mn = nan(n,1);  mx = nan(n,1);  st = strings(n,2);
    for i = 1:n
        lp.obj = zeros(nCols,1);  lp.obj(i) = 1;
        lp.modelsense = 'max';  s = gurobi(lp, pL);  st(i,1) = string(s.status);
        if ismember(s.status, {'OPTIMAL','SUBOPTIMAL'}), mx(i) = s.x(i); end
        lp.modelsense = 'min';  s = gurobi(lp, pL);  st(i,2) = string(s.status);
        if ismember(s.status, {'OPTIMAL','SUBOPTIMAL'}), mn(i) = s.x(i); end
    end
    info = struct('ATP0',ATP0,'OFF0',OFF0,'PAR0',PAR0,'delta',delta, ...
                  'nNaN',sum(isnan(mn)|isnan(mx)),'status',st,'xRef',r0.x(1:n));
end