% Start with a solved hank_prices or hank_two_assets model (Dynare 7.2).
% One euro of cash per household at q=0; hold wages, taxes and returns fixed.
Mpc = oo_.heterogeneity.dr.J_ha.SUM_c.Tr;
quarter = (0:11)';                       % Spending quarters shown.
cash_now = 100 * Mpc(quarter+1,1);       % Cents spent in each quarter.
cum_now = cumsum(cash_now);              % Cents spent since receipt.
impc = table(quarter,cash_now,cum_now);
disp(impc);
