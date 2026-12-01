% Exercise 1. Run immediately after: dynare hank_prices noclearall
% Both columns are euros of consumption per euro; row labels identify the denominator.
if ~exist('oo_','var') || ~exist('M_','var') || ~strcmp(M_.fname,'hank_prices')
    error('Use the sticky-price baseline workspace, before opening another model.');
end

% Equilibrium response to the persistent uniform transfer: euros per gross euro paid.
dC = oo_.irfs.C_eps_T(:);
dTr = oo_.irfs.Tr_eps_T(:);
ge0 = dC(1)/dTr(1);
geYear = sum(dC(1:4))/sum(dTr(1:4));

% Household block: spend one euro paid only in quarter 0, with other inputs fixed.
J = oo_.heterogeneity.dr.J_ha.SUM_c.Tr;
mpc0 = J(1,1);
mpcYear = sum(J(1:4,1));
cash_prices = J(:,1);               % Keep this column for the portfolio comparison.

transfer_mpc = table([ge0;mpc0],[geYear;mpcYear], ...
    'VariableNames',{'Impact','FirstYear'}, ...
    'RowNames',{'Equilibrium_per_gross_euro','Household_per_one_off_euro'});
disp(transfer_mpc);
