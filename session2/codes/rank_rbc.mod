// QEA Heterogeneity, Session 2 -- representative-household RBC benchmark.
// Gauthier Vermandel, Universite Paris Dauphine-PSL.
// Run: dynare rank_rbc noclearall  (Dynare 7.2, MATLAB R2025a).
// Same technology, mean efficient labor, preferences and TFP shock as ha_rbc.mod.
// Default: same beta, distinct steady states.
// For the matched-rate comparison, the plotting script passes -DR_HA=<HA return>.
// This changes representative beta; it is not a same-preference comparison.
// The model is RBC, without nominal rigidities.

var
    Y       // Aggregate output.
    r       // Net return on capital.
    w       // Wage per efficiency unit.
    K       // End-of-period aggregate capital.
    C       // Representative-household consumption.
    I       // Aggregate investment.
    z       // Log aggregate productivity deviation.
;
varexo
    eps_z   // Innovation to aggregate log productivity.
;
parameters
    alpha   // Capital share.
    delta   // Depreciation per model period.
    sigma   // Relative risk aversion / inverse EIS.
    Zbar    // Productivity normalization.
    beta    // Discount factor in this representative economy.
    rho_z   // Aggregate productivity persistence.
    L       // Mean efficient labor common to the two economies.
;

// 1. ECONOMIC CALIBRATION -- match the ha_rbc primitives.
alpha = 0.36;
delta = 0.08;
sigma = 3;
Zbar = 1;
rho_z = 0.8;
// ha_rbc: invariant income shares (1/11,10/11), efficiencies (0.1,1).
L = (1/11)*0.1+(10/11)*1;
@#ifdef R_HA
    % Pass R_HA explicitly from the current HA workspace, not a target.
    // Do not interpret this run as a same-preference comparison.
    beta = 1/(1+@{R_HA});
@#else
    // Same preferences: r_RA=1/beta-1, usually above the risky HA return.
    beta = 0.9536;
@#endif

// 2. EQUATIONS -- same capital dating and productivity process as ha_rbc.
model;
    [name='Representative-household Euler equation']
    1 = beta*(1+r(+1))*(C/C(+1))^sigma;
    [name='Representative-household budget']
    C+K = (1+r)*K(-1)+w*L;
    [name='Production']
    Y = Zbar*exp(z)*K(-1)^alpha*L^(1-alpha);
    [name='Net capital return']
    r = alpha*Zbar*exp(z)*(K(-1)/L)^(alpha-1)-delta;
    [name='Wage']
    w = (1-alpha)*Zbar*exp(z)*(K(-1)/L)^alpha;
    [name='Investment']
    I = K-(1-delta)*K(-1);
    [name='Aggregate productivity']
    z = rho_z*z(-1)+eps_z;
end;

// 3. STATIONARY EQUILIBRIUM -- explicit aggregate formulas.
steady_state_model;
    z = 0;
    r = 1/beta-1;
    K = L*(alpha*Zbar/(r+delta))^(1/(1-alpha));
    Y = Zbar*K^alpha*L^(1-alpha);
    w = (1-alpha)*Y/L;
    I = delta*K;
    C = Y-I;
end;

// 4. PRODUCTIVITY INNOVATION AND FIRST-ORDER SOLUTION.
shocks;
    var eps_z;
    stderr 0.01;
end;
steady;
check;
stoch_simul(order=1,irf=80,nograph,noprint);

// 5. SAVE MODEL RESULTS; figures belong in plot_ha_rank_rbc.m.
@#ifdef R_HA
    save('rank_rbc_matched_results.mat','M_','oo_','options_','-v7');
@#else
    save('rank_rbc_results.mat','M_','oo_','options_','-v7');
@#endif
