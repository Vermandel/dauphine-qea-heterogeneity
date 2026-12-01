function [gapK,gapL] = ha_labor_trial(M_,opts,income,grids,rate,labor)
% Exercise 6: solve households at a given pair (r,L), not a market equilibrium.
% Read the aggregate recipe and household equations from the student's .mod file.
	M_.params(strcmp(M_.param_names,'r_ss')) = rate;
	M_.params(strcmp(M_.param_names,'L_ss')) = labor;
	recipe = str2func([M_.fname '.steadystate']);
	[y,params,check] = recipe(NaN(M_.endo_nbr,1),zeros(M_.exo_nbr,1),M_.params);
	if check == 0 && all(isfinite(y(1:M_.orig_endo_nbr)))	% Finite trial prices and quantities.
	else
		error('Check the aggregate steady_state_model at the trial pair.');
	end
	M_.params = params;
	seed.agg = cell2struct(num2cell(y(1:M_.orig_endo_nbr)),M_.endo_names(1:M_.orig_endo_nbr),1);
	p = cell2struct(num2cell(params),cellstr(M_.param_names),1);
	seed.shocks.grids.e = income.values;
	seed.shocks.Pi.e    = income.transition;
	seed.pol.grids.a = grids.policy;
	seed.d.grids.a   = grids.distribution;
	seed.pol.order = {'e','a'};
	seed.pol.values = ha_policy_guess(M_,seed.agg,p,grids.policy(:)',income.values(:));

	% A trial need not clear either market; household convergence is still required.
	opts.calibration.tolf = Inf;
	opts.calibration.verbosity = 0;
	opts.time_iteration.verbosity = 0;
	opts.time_iteration.solver_stop_on_error = true;
	tmp = heterogeneity.compute_steady_state(M_,opts,struct,seed);
	if all(isfinite(tmp.mat.F),'all') && max(abs(tmp.mat.F),[],'all') <= 1e-6
	else
		error('The household equations did not converge at this trial pair.');
	end

	% Put end-of-period policies on the histogram grid before weighting by mass.
	s = tmp.steady_state;
	aP = s.pol.grids.a(:);
	aD = s.d.grids.a(:);
	assets = interp1(aP,s.pol.values.a.',aD,'linear').';	% Household asset supply.
	work   = interp1(aP,s.pol.values.n.',aD,'linear').';	% Efficient labor, not raw hours.
	gapK = s.agg.K - sum(s.d.hist.*assets,'all');	% Capital demand minus supply.
	gapL = s.agg.L - sum(s.d.hist.*work,'all');	% Labor used minus labor supplied.
end
