% Dauphine QEA -- Heterogeneity, Session 2.
% Gauthier Vermandel, Universite Paris Dauphine-PSL.
% Student starting file: dynare ha_rbc_steady noclearall.
% Baseline stationary equilibrium only: no fiscal/labor extension, no IRFs.
% Keep the four shared helpers listed in README_ha_rbc.md beside this file.
% Same logic as Session 1: explicit formulas + one scalar market-clearing solve.

heterogeneity_dimension households;
var(heterogeneity=households)
	c	% Household consumption.
	a	% End-of-period household assets.
;
varexo(heterogeneity=households)
	e	% Individual labor efficiency, with the Markov process calibrated below.
;
var
	Y	% Aggregate output.
	r	% Net return on capital.
	w	% Wage per efficiency unit.
	K	% End-of-period aggregate capital.
	C	% Aggregate consumption.
	I	% Aggregate investment.
;

parameters
	alpha	% Capital share in production.
	delta	% Depreciation per model period.
	sigma	% Relative risk aversion / inverse EIS.
	beta	% Household discount factor.
	a_bar	% Economic lower bound on household assets.
	e_low	% Labor efficiency in the low-income state.
	e_high	% Labor efficiency in the high-income state.
	p_ll	% Probability of remaining in the low-income state.
	p_hh	% Probability of remaining in the high-income state.
	pi_low	% Invariant population share in the low-income state.
	L	% Mean efficient labor implied by the income process.
	r_ss	% Trial stationary rate: determined by the solver, NOT calibrated.
;

% 1. ECONOMIC CALIBRATION -- preferences, technology, borrowing limit.
alpha = 0.36;	% Capital share.
delta = 0.08;	% Depreciation per model period.
sigma = 3;	% Relative risk aversion / inverse EIS.
beta = 0.9536;	% Fixed patience: the solver will not recalibrate it.
a_bar = 0;	% Minimum assets; use a negative value to permit borrowing.

% 2. IDIOSYNCRATIC CALIBRATION -- no equilibrium solve in this section.
% p_ll = P(low tomorrow | low today); p_hh = P(high tomorrow | high today).
e_low  = 0.1;	% Low labor efficiency.
e_high = 1;	% High labor efficiency.
p_ll   = 0.50;	% Persistence of the low-income state.
p_hh   = 0.95;	% Persistence of the high-income state.
% Two-state invariant shares follow from pi_low*(1-p_ll) = (1-pi_low)*(1-p_hh).
pi_low = (1-p_hh)/(2-p_ll-p_hh);	% Invariant low-income share.
L = pi_low*e_low+(1-pi_low)*e_high;	% Efficiency weighted by invariant shares.
% Explicit translation into a Markov object; this local helper is NOT Dynare syntax.
income = ha_markov_chain([e_low;e_high],[p_ll,1-p_ll;1-p_hh,p_hh]);

% 3. INITIAL VALUE -- separate from the fixed economic calibration.
% The representative-agent benchmark is r_RA = 1/beta-1.
% It is a useful reference, but use a strictly LOWER rate for the risky HA problem.
% r_ss is only the starting value. It will change until the capital market clears.
r_ss = 1/beta-1-0.01;

% 4. THE ECONOMIC MODEL -- unchanged by numerical grid choices.
model(heterogeneity=households);
	[name='Euler and borrowing constraint']
	1 = beta*(1+r(+1))*c^sigma*c(+1)^(-sigma) _|_ a >= a_bar;
	[name='Household budget']
	c+a = (1+r)*a(-1)+w*e;
end;
model;
	[name='Production']
	Y = K(-1)^alpha*L^(1-alpha);
	[name='Net capital return']
	r = alpha*(K(-1)/L)^(alpha-1)-delta;
	[name='Wage']
	w = (1-alpha)*(K(-1)/L)^alpha;
	[name='Capital market clearing']
	K = SUM(a);
	[name='Aggregate consumption']
	C = SUM(c);
	[name='Investment']
	I = K-(1-delta)*K(-1);
end;

% 5. CLOSED-FORM AGGREGATES AT A TRIAL RATE -- like the OLG steady_state_model.
% These formulas are re-evaluated at EVERY rate tried by the scalar solver.
% Only the capital-market condition still requires a numerical root.
steady_state_model;
	r = r_ss;
	K = L*(alpha/(r+delta))^(1/(1-alpha));
	Y = K^alpha*L^(1-alpha);
	w = (1-alpha)*Y/L;
	I = delta*K;
	C = Y-I;
	% Dynare 7.2 adapter: the two SUM moments are still UNCOMPUTED here.
	% Never set them equal to K or C. The HA solver computes their actual values.
	yagg = repmat(NaN,2,1);
end;

% 6. NUMERICAL REPRESENTATION 
% A less risky income process can make distribution convergence slower.
% Raise the iteration cap, not the convergence tolerance.
options_.heterogeneity.forward.max_iter = 50000;
% Nodes represent possible states
grids = ha_asset_grids(	a_bar, ...	% Borrowing limit: lower bound of both asset grids.
						150, ...	% Upper asset bound (numerical, not an economic constraint).
						120, ...	% Number of asset nodes for household policies.
						600);		% Number of asset nodes for the stationary distribution.
% One unknown, one equation. Bounds must bracket a zero and satisfy beta*(1+r)<1.
clear search;
search(1) = struct('parameter','r_ss','equation','Capital market clearing','bracket',[0.005,1/beta-1-0.001]);

% 7. STATIONARY EQUILIBRIUM.
% At each trial price, households start from the model's own equations: assets
% kept, a = a(-1), and the budget solved for c. Dynare then solves the Euler
% condition and the distribution; the search clears the named market.
[oo_.heterogeneity,M_.params,ss_report] = ...
	ha_stationary_equilibrium(M_,options_.heterogeneity,income,grids,search);
ss = oo_.heterogeneity.steady_state.agg;
fprintf('\nStationary r = %.8f; K = %.8f; beta = %.8f\n',ss.r,ss.K,M_.params(strcmp(M_.param_names,'beta')));

% 8. ANALYSIS AND EXERCISES.
s = oo_.heterogeneity.steady_state;	% Stationary solution
% Add the exercise calculations and figures below.
