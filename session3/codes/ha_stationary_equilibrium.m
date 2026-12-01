function [ha_result,params,report] = ha_stationary_equilibrium(M_,options_het,income,grids,search,conditions,asset_retention)
% Dauphine QEA -- Heterogeneity. Gauthier Vermandel, Universite Paris Dauphine-PSL.
% Local adapter, not Dynare source. One asset a, one Markov state e, several markets.
% search(q): parameter, equation (name tag), bracket [lower upper].
% Optional search(q).scale rescales that market residual (default: 1).
% Optional conditions: independent required equation names, separate from search.
% Optional asset_retention: numerical starting assets (default 1), not preferences.
% With five arguments only, coverage is not declared: all equations are still checked.
% report.closure gives counts and a finite-difference local Jacobian diagnostic.
% report.diagnostics: signed residual of EVERY aggregate equation (targeted or not)
% and a separate household-block check, printed automatically at the returned
% candidate or, if the search fails, at the last candidate actually evaluated.
% Reuse on a modified solution: d = ss_report.diagnose(oo_het,params);
% ss_report.print_diagnostics(d,'title'). Read-only: it never changes the solution.
% A local rank test does not prove global existence, uniqueness or grid accuracy.
% At each trial, ha_policy_guess builds starting policies from the model's own
% household equations: a starting point, NOT the household solution.
%
% At every trial, evaluate steady_state_model and keep BOTH its aggregates and
% its updated parameters. Solve households/distribution, then close the markets.
% One market uses fzero; several use csolve (bundled with Dynare, no extra toolbox).
% Both stop once every target residual is below market_tolerance (1e-6).
% Bounds in the vector case delimit admissible trials, not a multivariate bracket.

if nargin<7
	asset_retention = 1;
end

v = sscanf(dynare_version,'%d.%d');
if numel(v)>=2 && (v(1)>7 || (v(1)==7 && v(2)>=1))	% Check the Dynare version
else
	error(['This HA model requires Dynare 7.1 or later; validation uses 7.2.']);
end
if numel(M_.heterogeneity)==1 && isequal(M_.heterogeneity(1).exo_names,{'e'})	% Check the supported state structure
else
	error(['This adapter requires one heterogeneity dimension and one Markov state named e.']);
end
if isstruct(search) && ~isempty(search) && all(isfield(search,{'parameter','equation','bracket'}))	% Check the search inputs
else
	error(['Supply a search structure for each market.']);
end
% MATLAB leaves an empty structure slot if search(2) is removed but search(3) remains.
empty_slot = arrayfun(@(entry) isempty(entry.parameter) && isempty(entry.equation) && isempty(entry.bracket),search);
search_slot = find(~empty_slot);	% Keep the index the student wrote, even after an empty slot.
search(empty_slot) = [];
valid_names = arrayfun(@(entry) ischar(entry.parameter) && isrow(entry.parameter) && ~isempty(entry.parameter) ...
	&& ischar(entry.equation) && isrow(entry.equation) && ~isempty(entry.equation),search);
if all(valid_names)
else
	error('HA:ClosureSearch',['Each populated search entry needs a nonempty parameter name and equation name.']);
end
parameter_names = cellstr(M_.param_names);
aggregate_names = M_.endo_names(1:M_.orig_endo_nbr);
aggregate_recipe = str2func([M_.fname '.steadystate']);
original_params = M_.params;
n = numel(search);
i_unknown = zeros(n,1);
i_target = zeros(n,1);
bounds = zeros(n,2);
scale = ones(n,1);
tags = M_.equations_tags;
% The required conditions must not disappear when a search entry is removed.
explicit_conditions = nargin>=6;
if explicit_conditions
	if isstring(conditions)
		conditions = cellstr(conditions);
	end
else
	conditions = {search.equation};
end
if iscellstr(conditions) && ~isempty(conditions) && numel(unique(conditions))==numel(conditions)
else
	error('HA:ClosureConditions',['Supply distinct required stationary equation names.']);
end
conditions = conditions(:)';
missing = setdiff(conditions,{search.equation},'stable');
extra = setdiff({search.equation},conditions,'stable');
if numel(conditions)==n
else
	if numel(conditions)>n
		error('HA:ClosureCount',['Stationary closure: %d required conditions but %d free parameters. ' ...
			'Missing %d degree(s) of freedom if these conditions are independent. ' ...
			'Conditions without a search entry: %s.'],numel(conditions),n,numel(conditions)-n,strjoin(missing,', '));
	else
		error('HA:ClosureCount',['Stationary closure: %d free parameters but %d required conditions. ' ...
			'Fix %d parameter(s) or supply the missing independent conditions.'],n,numel(conditions),n-numel(conditions));
	end
end
if isempty(missing) && isempty(extra)
else
	error('HA:ClosureCoverage',['The search does not cover the declared closure. Missing: %s. Unexpected: %s.'], ...
		strjoin(missing,', '),strjoin(extra,', '));
end
for q = 1:n
	index = find(strcmp(parameter_names,search(q).parameter));
	if numel(index)==1	% Check that the parameter is declared once
	else
		error(['Declare the search parameter %s in the .mod.'],search(q).parameter);
	end
	i_unknown(q) = index;
	match = strcmp(tags(:,2),'name') & strcmp(tags(:,3),search(q).equation);
	if nnz(match)==1	% Check that the equation name is unique
	else
		error(['Give the market "%s" a unique name tag in model.'],search(q).equation);
	end
	i_target(q) = tags{find(match),1};
	interval = search(q).bracket(:)';
	if numel(interval)==2 && isreal(interval) && all(isfinite(interval)) && interval(1)<interval(2)	% Check the two admissible bounds
	else
		error(['Supply two increasing finite bounds for %s.'],search(q).parameter);
	end
	bounds(q,:) = interval;
	if isfield(search,'scale') && ~isempty(search(q).scale)
		scale(q) = search(q).scale;
	end
end
if numel(unique(i_unknown))==n && numel(unique(i_target))==n	% Check distinct unknowns and equations
else
	error('HA:ClosureDuplicate',['Use distinct free parameters and distinct stationary conditions.']);
end
if all(isfinite(scale)) && all(scale>0) && isreal(scale)	% Check positive residual scales
else
	error(['Residual scales must be finite and strictly positive.']);
end
initial_value = original_params(i_unknown);
if all(isfinite(initial_value)) ...
		&& isreal(initial_value) ...
		&& all(initial_value>bounds(:,1)) ...
		&& all(initial_value<bounds(:,2))	% Check starting values inside the bounds
else
	error(['Each starting value must lie strictly inside its search bounds.']);
end

% Stopping rule of the market search: every target residual below 1e-6, the usual
% accuracy of Dynare's steady-state and perfect-foresight solvers. The grid error
% on equilibrium prices is far larger (see README_ha_rbc.md).
market_tolerance = 1e-6;

% Do not calibrate parameters inside the HA solver. Off-equilibrium aggregate
% gaps are expected here; household and distribution convergence remain required.
options_het.calibration.tolf = Inf;
options_het.calibration.verbosity = 0;
options_het.time_iteration.verbosity = 0;
options_het.time_iteration.solver_stop_on_error = true;
input = struct;
input.shocks.grids.e = income.values;
input.shocks.Pi.e = income.transition;
input.pol.grids.a = grids.policy;
input.pol.order = {'e','a'};
input.d.grids.a = grids.distribution;
ha_result = struct;
params = original_params;
trace = zeros(0,2*n);
solved = {};	% Household solution behind each row of trace, reused if asked again.
diagnostic_mode = false;
diagnostic_seed = struct;
candidate = struct('available',false);	% Last household solution actually evaluated.
roles = struct('target',i_target,'unknown',{{search.parameter}},'search_index',search_slot,'scale',scale, ...
	'tolerance',market_tolerance,'grids',grids);
share_candidate('none','No candidate evaluated yet',[],[],'');	% Never show a stale model.
fprintf('\nStationary equilibrium: %d unknown(s), %d condition(s)\n',n,n);
for q = 1:n
	fprintf('  search(%d): %s -> %s\n',search_slot(q),search(q).parameter,search(q).equation);
end

% The starting value is genuinely evaluated. Scalar bounds must bracket a zero.
try	% On failure, report the last evaluated candidate, then fail as before.
g0 = market_gap(initial_value);
if max(abs(g0)./scale)<=market_tolerance
	root = initial_value;
elseif n==1
	interval = bounds;
	glo = market_gap(interval(1));
	if glo*g0<=0
		interval(2) = initial_value;
	else
		ghi = market_gap(interval(2));
		if g0*ghi<=0	% Check the sign change
		else
			error(['No sign change: revise search.bracket or the economic calibration.']);
		end
		interval(1) = initial_value;
	end
	% fzero stops at the first trial whose residual meets the tolerance.
	stop_rule = @(x,values,state) strcmp(state,'iter') && abs(values.fval)/scale<=market_tolerance;
	[root,~,flag] = fzero(@market_gap,interval,optimset('Display','off','OutputFcn',stop_rule));
	if flag>0 || flag==-1	% Check scalar convergence (-1: stopped by the tolerance rule)
	else
		error(['The scalar market-clearing search did not converge.']);
	end
else
	% A logistic change of variables keeps all trials inside the specified box.
	% csolve solves the equations simultaneously, not one market after another.
	z0 = log((initial_value-bounds(:,1))./(bounds(:,2)-initial_value));
	% csolve stops when the sum of absolute residuals is below the tolerance.
	[z,flag] = csolve(@bounded_gap,z0,[],market_tolerance,50);
	if flag==0	% Check joint market convergence
	else
		error('HA:StationaryConvergence',['The joint search did not converge (code %d). ' ...
			'A convergence failure alone does not identify a missing degree of freedom. Check guesses, bounds, scaling and feasibility.'],flag);
	end
	root = from_unbounded(z);
end

% Retrieve the stored solution at the root, so that returned parameters,
% policies and prices agree. The root is not solved a second time.
gap = market_gap(root);
catch search_error
	if candidate.available
		failed_diagnostics = ha_ss_diagnostics(M_,candidate.result,candidate.params,options_het,roles);
		if candidate.household_ok
			household_text = 'household check passed';
		else
			household_text = 'household check FAILED';
		end
		failed_title = sprintf(['SEARCH FAILED -- last evaluated candidate (eval %d, %s, %s)' ...
			'; NOT an equilibrium'],candidate.eval,trial_text(candidate.trial),household_text);
		print_ss_diagnostics(failed_diagnostics,failed_title);
		share_candidate('failed',failed_title,candidate.result,candidate.params,search_error.message);
	else
		fprintf('\nSEARCH FAILED before any household solution was available: no diagnostics.\n');
		share_candidate('failed','SEARCH FAILED before any household solution',[],[],search_error.message);
	end
	rethrow(search_error);
end
% Keep the candidate available on error, but reserve STEADY-STATE RESULTS for an accepted solution.
diagnostics = ha_ss_diagnostics(M_,ha_result,params,options_het,roles);
share_candidate('rejected',sprintf('Candidate rejected by the final checks (%s)',trial_text(root)), ...
	ha_result,params,'final acceptance checks failed');	% Updated below if accepted.
try
	if all(isfinite(gap)) && max(abs(gap)./scale)<=market_tolerance	% Check all target markets
	else
		error(['At least one target market residual exceeds the 1e-6 tolerance. Inspect ss_report trials.']);
	end
	if all(isfinite(ha_result.mat.G)) && isreal(ha_result.mat.G)	% Check finite real aggregate residuals
	else
		error(['An aggregate equation has an invalid residual at the returned equilibrium.']);
	end
	aggregate_residual = max(abs(ha_result.mat.G));
	% The other equations inherit the market gaps multiplied by prices (Walras' law).
	if aggregate_residual<=10*market_tolerance	% Check every aggregate equation
	else
		failed = find(abs(ha_result.mat.G)>10*market_tolerance);
		failed_names = cell(size(failed));
		for k = 1:numel(failed)
			row = cellfun(@(x) isequal(x,failed(k)),tags(:,1)) & strcmp(tags(:,2),'name');
			if any(row)
				failed_names{k} = tags{find(row,1),3};
			else
				failed_names{k} = sprintf('Equation %d',failed(k));
			end
		end
		error('HA:UnclearedCondition',['Uncleared stationary condition(s): %s. ' ...
			'Check for an omitted independent condition/free parameter or an inconsistent steady_state_model. ' ...
			'A residual alone does not establish which cause applies.'],strjoin(failed_names,', '));
	end
	top_mass = sum(ha_result.steady_state.d.hist(:,end));
	upper_margin = grids.policy(end)-max(ha_result.steady_state.pol.values.a(:));
	if top_mass<1e-6 && upper_margin>=-1e-7	% Check that the numerical asset ceiling is inactive
	else
		error(['Asset domain too small: raise the upper endpoint and check grid convergence.']);
	end
catch final_error
	print_ss_diagnostics(diagnostics,sprintf('Rejected candidate (%s); NOT an equilibrium',trial_text(root)));
	rethrow(final_error);
end
% Unlike the earlier adapter, return derived parameters too, not original_params.
changed = find(~isfinite(original_params) | params~=original_params);
changed = setdiff(changed,i_unknown);
report = struct;
report.unknown = {search.parameter};
report.equation = {search.equation};
if n==1
	report.unknown = search.parameter;
	report.equation = search.equation;
end
report.initial_value = initial_value;
report.root = root;
report.bracket = bounds;
report.market_residual = gap;
report.aggregate_residual = aggregate_residual;
report.household_residual = max(abs(ha_result.mat.F),[],'all');
report.initial_asset_retention = asset_retention;
report.derived_parameters = parameter_names(changed);
report.derived_values = params(changed);
report.top_grid_mass = top_mass;
report.policy_upper_margin = upper_margin;
report.trace = trace;
report.market_tolerance = market_tolerance;
report.trace_columns = [{search.parameter},strcat({search.equation},' residual')];
report.diagnostics = diagnostics;
report.diagnose = @(oo_het,p) ha_ss_diagnostics(M_,oo_het,p,options_het,roles);
report.print_diagnostics = @print_ss_diagnostics;
try
	report.closure = closure_diagnostic(root);
catch diagnostic_error
	% onCleanup restores the root objects even if a perturbed household solve fails.
	report.closure = struct('status','unavailable','unknown_count',n, ...
		'condition_count',numel(conditions),'explicit_conditions',explicit_conditions, ...
		'conditions',{conditions},'message',diagnostic_error.message);
	warning('HA:ClosureDiagnosticUnavailable',['Local rank diagnostic unavailable: %s'],diagnostic_error.message);
end
share_candidate('accepted',sprintf('Accepted equilibrium (%s)',trial_text(root)),ha_result,params,'');
print_ss_levels(M_,ha_result);
print_ss_diagnostics(diagnostics,sprintf('Accepted equilibrium (%s)',trial_text(root)));
fprintf('Converged: maximum aggregate residual = %.3e\n',aggregate_residual);

	function diagnostic = closure_diagnostic(point)
		% Re-solve households/distribution for every perturbation, not just aggregates.
		saved_result = ha_result;
		saved_params = params;
		saved_mode = diagnostic_mode;
		saved_seed = diagnostic_seed;
		cleanup = onCleanup(@() restore_diagnostic_state(saved_result,saved_params,saved_mode,saved_seed)); %#ok<NASGU>
		diagnostic_mode = true;
		diagnostic_seed = saved_result.steady_state.pol.values;
		x_scale = max(abs(point),0.01);
		steps = min(1e-4*x_scale,0.25*min(point-bounds(:,1),bounds(:,2)-point));
		if all(isfinite(steps)) && all(steps>0) && all(point+steps~=point) && all(point-steps~=point)
		else
			error(['No usable two-sided perturbation inside the search bounds.']);
		end
		jacobians = zeros(n,n,2);
		for level = 1:2
			for column = 1:n
				delta_x = steps(column)/level;
				plus = point;
				minus = point;
				plus(column) = plus(column)+delta_x;
				minus(column) = minus(column)-delta_x;
				g_plus = market_gap(plus);
				g_minus = market_gap(minus);
				jacobians(:,column,level) = (g_plus-g_minus)/(2*delta_x);
			end
		end
		scaled_h = (jacobians(:,:,1).*x_scale')./scale;
		scaled_half = (jacobians(:,:,2).*x_scale')./scale;
		values = svd(scaled_half);
		fd_difference = norm(scaled_half-scaled_h,2);
		tolerance = max(1e-6*max(1,values(1)),10*fd_difference);
		local_rank = sum(values>tolerance);
		rank_h = sum(svd(scaled_h)>tolerance);
		diagnostic = struct;
		diagnostic.unknown_count = n;
		diagnostic.condition_count = numel(conditions);
		diagnostic.explicit_conditions = explicit_conditions;
		diagnostic.conditions = conditions;
		diagnostic.unknowns = {search.parameter};
		diagnostic.jacobian_equations = {search.equation};
		diagnostic.point = point;
		diagnostic.steps = steps;
		diagnostic.variable_scale = x_scale;
		diagnostic.residual_scale = scale;
		diagnostic.jacobian = jacobians(:,:,2);
		diagnostic.scaled_jacobian = scaled_half;
		diagnostic.singular_values = values;
		diagnostic.fd_difference = fd_difference;
		diagnostic.rank_tolerance = tolerance;
		diagnostic.rank = local_rank;
		diagnostic.rank_at_larger_step = rank_h;
		diagnostic.extra_evaluations = 4*n;
		if values(1)>0
			diagnostic.relative_smallest_singular_value = values(end)/values(1);
		else
			diagnostic.relative_smallest_singular_value = 0;
		end
		if local_rank==n && rank_h==n
			diagnostic.status = 'full_local_rank';
		else
			diagnostic.status = 'rank_not_confirmed';
			warning('HA:ClosureRank',['Stationary Jacobian rank %d/%d at the reported tolerance. ' ...
				'Check redundant conditions, weakly identified parameters, scaling, grid kinks or finite-difference noise. ' ...
				'This is not proof that a root is absent or nonunique.'],local_rank,n);
		end
		diagnostic.scope = 'Local finite-difference diagnostic, not proof of global existence, uniqueness or grid convergence.';
		fprintf('Stationary closure: %d free parameter(s), %d condition(s), local Jacobian rank %d/%d.\n', ...
			n,numel(conditions),local_rank,n);
	end

	function restore_diagnostic_state(saved_result,saved_params,saved_mode,saved_seed)
		% Do not return the last perturbed household solution as the equilibrium.
		ha_result = saved_result;
		params = saved_params;
		diagnostic_mode = saved_mode;
		diagnostic_seed = saved_seed;
	end

	function share_candidate(status,label,oo_het,p,message)
		% Shared with ha_resid.m: inspect this candidate in one line, without solving.
		shared = struct('status',status,'label',label,'model',M_.fname,'result',oo_het, ...
			'params',p,'message',message, ...
			'diagnose',@(o,q) ha_ss_diagnostics(M_,o,q,options_het,roles), ...
			'print',@print_ss_diagnostics);
		assignin('base','ha_candidate',shared);
	end

	function text = trial_text(values)
		parts = cell(1,n);
		for k = 1:n
			parts{k} = sprintf('%s = %.8g',search(k).parameter,values(k));
		end
		text = strjoin(parts,', ');
	end

	function trial = from_unbounded(z)
		trial = bounds(:,1)+(bounds(:,2)-bounds(:,1)).*(0.5+0.5*tanh(z/2));
	end

	function residual = bounded_gap(z)
		residual = market_gap(from_unbounded(z))./scale;
	end

	function residual = market_gap(trial)
		trial = trial(:);
		if ~diagnostic_mode && ~isempty(trace)
			known = find(all(abs(trace(:,1:n)-trial')<=1e-12*max(1,abs(trial')),2),1);
			if ~isempty(known)	% A price already solved, up to rounding: fzero and csolve ask again
				ha_result = solved{known}.result;
				params = solved{known}.params;
				residual = trace(known,n+1:end)';
				candidate = struct('available',true,'result',ha_result,'params',params, ...
					'trial',trial,'eval',known,'household_ok',true);
				return
			end
		end
		trial_model = M_;
		trial_model.params(i_unknown) = trial;
		[y,p_after,check] = aggregate_recipe(NaN(M_.endo_nbr,1), ...
			zeros(M_.exo_nbr+M_.exo_det_nbr,1),trial_model.params);
		if check==0 && isreal(p_after) && all(isfinite(p_after))	% Check the parameters returned by the recipe
		else
			error(['steady_state_model returned invalid parameters; initialize every parameter.']);
		end
		if all(abs(p_after(i_unknown)-trial)<=1e-12)	% Check that the recipe preserves the trial unknowns
		else
			error(['steady_state_model must not overwrite the search parameters.']);
		end
		% This propagation is essential: Gbar=gy*Y can enter the household budget.
		trial_model.params = p_after;
		y = y(1:M_.orig_endo_nbr);
		if all(isfinite(y)) && isreal(y)	% Check all trial aggregates
		else
			error(['steady_state_model must supply every original aggregate variable.']);
		end
		input.agg = cell2struct(num2cell(y),aggregate_names,1);
		p = cell2struct(num2cell(p_after),parameter_names,1);
		if isfield(p,'beta') && isfield(input.agg,'r')
			if p.beta>0 && p.beta<1 && p.beta*(1+input.agg.r)<1	% Check admissible stationary prices
			else
				error(['For this stationary risky-asset problem, require 0<beta<1 and beta*(1+r)<1.']);
			end
		end
		if isfield(p,'a_bar')
			if abs(grids.policy(1)-p.a_bar)<=1e-12 && abs(grids.distribution(1)-p.a_bar)<=1e-12	% Check both borrowing-limit endpoints
			else
				error(['Both asset grids must start at the borrowing limit a_bar.']);
			end
		end
		% No restriction L=mean(e): an endogenous labor policy can supply SUM(n).
		% Restart from the same model-based starting policy at each trial price.
		input.pol.values = ha_policy_guess(M_,input.agg,p,grids.policy(:)',income.values(:),asset_retention);
		if diagnostic_mode
			% A nearby optimum is an initial guess only: solve again to the same tolerance.
			input.pol.values = diagnostic_seed;
		end
		params_check = [];
		captured_output = evalc('[ha_result,params_check] = heterogeneity.compute_steady_state(trial_model,options_het,struct,input);'); %#ok<NASGU>
		if ~diagnostic_mode	% Keep it even if a later check on this trial fails.
			candidate = struct('available',true,'result',ha_result,'params',p_after, ...
				'trial',trial,'eval',size(trace,1)+1,'household_ok',false);
		end
		if isequal(params_check,p_after)	% Check parameter propagation through Dynare
		else
			error(['The household solver unexpectedly changed parameters outside steady_state_model.']);
		end
		% A small policy-iteration change alone can mask an invalid household solution.
		household_residual = max(abs(ha_result.mat.F),[],'all');
		if isreal(ha_result.mat.F) && all(isfinite(ha_result.mat.F),'all') && household_residual<=market_tolerance	% Check the actual equations
		else
			error('HA:HouseholdResidual',['Household equation residual %.3e exceeds 1e-6. ' ...
				'Check time iteration and the numerical starting asset retention.'],household_residual);
		end
		params = p_after;
		if ~diagnostic_mode
			candidate.household_ok = true;
		end
		residual = ha_result.mat.G(i_target);
		residual = residual(:);
		if all(isfinite(residual)) && isreal(residual)	% Check valid market residuals
		else
			error(['Invalid market residual. Inspect the aggregate equations and policy guesses.']);
		end
		if diagnostic_mode
			% Rank probes are separate from the nonlinear solver trace.
		else
			trace(end+1,:) = [trial',residual'];
			solved{end+1} = struct('result',ha_result,'params',params);
			fprintf('Eval %3d | trials:',size(trace,1));
			fprintf(' %12.8f',trial);
			fprintf(' | gaps:');
			fprintf(' %+10.3e',residual);
			fprintf('\n');
		end
	end
end

function d = ha_ss_diagnostics(M_,oo_het,params,options_het,roles)
% Read-only steady-state diagnostics built on Dynare's own objects:
% mat.G (aggregate residuals), mat.F (household residuals on the policy grid),
% the complementarity bounds and the distribution transition (d.ind, Mu).
% Nothing is recomputed by a new solver; nothing is returned to the model.
mat = oo_het.mat;
H = M_.heterogeneity(1);
tol = roles.tolerance;
d = struct;
d.not_evaluable = {};
% ---- Aggregate equations: every equation, targeted or not ------------------
G = mat.G(:);
neq = numel(G);
names = cell(neq,1);
for k = 1:neq
	row = cellfun(@(x) isequal(x,k),M_.equations_tags(:,1)) & strcmp(M_.equations_tags(:,2),'name');
	if any(row)
		names{k} = M_.equations_tags{find(row,1),3};
	else
		names{k} = sprintf('Equation %d',k);
	end
end
% Which equations use a heterogeneous moment SUM(x)? Perturb Dynare's moments.
moments = cell(neq,1);
moments(:) = {''};
try
	Ix = mat.pol.x_bar_dash*mat.d.Phi*mat.d.hist;
	yagg = Ix(oo_het.indices.Ix.in_het);
	base = feval([M_.fname '.dynamic_resid'],mat.y,mat.x,params,[],yagg);
	if max(abs(base(:)-G))<=1e-12*max(1,max(abs(G)))
		for m = 1:numel(yagg)
			bumped = yagg;
			bumped(m) = bumped(m)+1e-6*max(1,abs(bumped(m)));
			moved = find(feval([M_.fname '.dynamic_resid'],mat.y,mat.x,params,[],bumped)~=base);
			label = sprintf('%s(%s)',upper(M_.heterogeneity_aggregates{m,1}), ...
				H.endo_names{M_.heterogeneity_aggregates{m,3}});
			for k = moved(:)'
				if k>M_.orig_endo_nbr	% Dynare's auxiliary copy of the moment.
					names{k} = ['Auxiliary copy of ' label];
					% The equations that use this auxiliary variable use the moment.
					y_bump = mat.y;
					y_bump(M_.endo_nbr+k) = y_bump(M_.endo_nbr+k)+1e-6*max(1,abs(y_bump(M_.endo_nbr+k)));
					users = find(feval([M_.fname '.dynamic_resid'],y_bump,mat.x,params,[],yagg)~=base);
					users = users(users~=k);
					moments(users) = strcat(moments(users),{' '},label);
				else
					moments{k} = strtrim([moments{k} ' ' label]);
				end
			end
		end
	else
		d.not_evaluable{end+1} = 'HA-moment labels: Dynare residual not reproduced.';
	end
catch
	d.not_evaluable{end+1} = 'HA-moment labels: aggregation objects unavailable.';
end
d.search_index = zeros(neq,1);
role = repmat({'untargeted'},neq,1);
limit = 10*tol*ones(neq,1);	% Same acceptance rule as the adapter.
for q = 1:numel(roles.target)
	d.search_index(roles.target(q)) = roles.search_index(q);
	role{roles.target(q)} = ['target: ' roles.unknown{q}];
	limit(roles.target(q)) = tol*roles.scale(q);
end
d.aggregate = table((1:neq)',names,strtrim(moments),role,G,limit,abs(G)<=limit & isfinite(G), ...
	'VariableNames',{'eq','equation','ha_moment','role','residual','tolerance','ok'});
% ---- Household block --------------------------------------------------------
sv = H.state_var(1);
e_grid = oo_het.steady_state.shocks.grids.(H.exo_names{1});
a_name = H.endo_names{sv};
a_pol = oo_het.steady_state.pol.grids.(a_name);
Ne = numel(e_grid);
F = mat.F;
node = @(j) sprintf('e=%.4g, %s=%.4g',e_grid(mod(j-1,Ne)+1),a_name,a_pol(floor((j-1)/Ne)+1));
hnames = cell(size(F,1),1);
for k = 1:size(F,1)
	row = cellfun(@(x) isequal(x,k),H.equations_tags(:,1)) & strcmp(H.equations_tags(:,2),'name');
	if any(row)
		hnames{k} = H.equations_tags{find(row,1),3};
	else
		if strncmp(H.endo_names{k},'MULT_',5)
			hnames{k} = sprintf('Complementary slackness (%s)',H.endo_names{k});
		else
			hnames{k} = sprintf('Auxiliary definition (%s)',H.endo_names{k});
		end
	end
end
checks = cell(0,5);	% {check, value, tolerance, ok, where}; households first
[lb,ub] = feval([M_.fname '.dynamic_het1_complementarity_conditions'],params);
mult = find(strncmp(H.endo_names,'MULT_',5));
x_now = mat.pol.x_bar;	% Current policies at the policy nodes.
binding = false(1,size(F,2));
if ~isempty(mult)	% Only constraints declared with _|_ in the model.
	v = find(isfinite(lb) | isfinite(ub));
	v = v(v<=H.orig_endo_nbr);
	for b = v'
		at_lower = isfinite(lb(b)) & abs(x_now(b,:)-lb(b))<=1e-9*max(1,abs(lb(b)));
		at_upper = isfinite(ub(b)) & abs(x_now(b,:)-ub(b))<=1e-9*max(1,abs(ub(b)));
		binding = binding | at_lower | at_upper;
	end
end
euler = [];
for k = 1:numel(mult)
	euler = [euler, H.aux_vars([H.aux_vars.endo_index]==mult(k)).eq_nbr]; %#ok<AGROW>
end
for k = 1:size(F,1)
	if ismember(k,euler)
		sets = {~binding,binding};
		label = {' -- interior nodes',' -- binding nodes'};
		for s = 1:2
			[value,where] = worst(F(k,sets{s}),find(sets{s}));
			if isempty(value)
				checks(end+1,:) = {[hnames{k} label{s}],NaN,tol,NaN,'no node in this set'}; %#ok<AGROW>
			else
				checks(end+1,:) = {[hnames{k} label{s}],value,tol,isreal(value) && isfinite(value) && abs(value)<=tol,node(where)}; %#ok<AGROW>
			end
		end
	else
		[value,where] = worst(F(k,:),1:size(F,2));
		checks(end+1,:) = {hnames{k},value,tol,isreal(value) && isfinite(value) && abs(value)<=tol,node(where)}; %#ok<AGROW>
	end
end
d.n_grid_checks = size(checks,1);	% Equality rows, before the one-sided feasibility checks.
if isempty(mult)
	d.not_evaluable{end+1} = 'Euler inequality: no occasionally binding constraint (_|_) in the model.';
else
	for k = 1:numel(mult)
		% Dynare form: (1-MULT) - RHS = 0, MULT*(a-a_bar) = 0. Inequality: MULT >= 0.
		[value,where] = smallest_margin(x_now(mult(k),:));
		checks(end+1,:) = {sprintf('Multiplier %s >= 0 (Euler inequality)',H.endo_names{mult(k)}), ...
			value,-tol,isreal(value) && isfinite(value) && value>=-tol,node(where)}; %#ok<AGROW>
	end
	v = find(isfinite(lb));
	v = v(v<=H.orig_endo_nbr);
	for b = v'
		[value,where] = smallest_margin(x_now(b,:)-lb(b));
		checks(end+1,:) = {sprintf('%s - lower bound >= 0',H.endo_names{b}),value,-tol,isreal(value) && isfinite(value) && value>=-tol,node(where)}; %#ok<AGROW>
	end
end
n_household_checks = size(checks,1);
d.binding_policy_nodes = nnz(binding);
d.policy_nodes = numel(binding);
% ---- Distribution -----------------------------------------------------------
hist = mat.d.hist(:);
a_d = roles.grids.distribution(:);
Na = numel(a_d);
checks(end+1,:) = {'Distribution mass - 1',sum(hist)-1,1e-8,abs(sum(hist)-1)<=1e-8,'all nodes'};
[value,where] = min(hist);
dnode = @(k) sprintf('e=%.4g, %s=%.4g',e_grid(mod(k-1,Ne)+1),a_name,a_d(floor((k-1)/Ne)+1));
checks(end+1,:) = {'Smallest distribution weight',value,-1e-12,value>=-1e-12,dnode(where)};
try
	% One forward step with Dynare's own next-asset brackets and shock matrix.
	x_next = mat.d.x_bar(sv,:)';
	ind = min(double(mat.d.ind(:,1)),Na-1);
	w_low = min(max((a_d(ind+1)-x_next)./(a_d(ind+1)-a_d(ind)),0),1);
	N = numel(hist);
	A = sparse([ind;ind+1],[(1:N)';(1:N)'],[w_low;1-w_low],Na,N);
	shock_of = mod((0:N-1)',Ne)+1;
	next = zeros(Ne,Na);
	for e2 = 1:Ne
		next(e2,:) = (A*(hist.*mat.Mu(shock_of,e2)))';
	end
	change = next(:)-hist;
	[largest,where] = max(abs(change));
	% Criterion chosen here (Dynare's own forward test is inside its MEX):
	% largest change of one weight, against 10 times options.forward.tol.
	limit_d = 10*options_het.forward.tol;
	checks(end+1,:) = {'Stationarity: max weight change, one step',change(where),limit_d, ...
		largest<=limit_d,sprintf('at %s; L1 change %.2e',dnode(where),sum(abs(change)))};
catch stationarity_error
	d.not_evaluable{end+1} = ['Stationarity step: ' stationarity_error.message];
end
top = sum(oo_het.steady_state.d.hist(:,end));
checks(end+1,:) = {'Mass on the top asset node',top,1e-6,top<1e-6,sprintf('%s=%.4g',a_name,a_d(end))};
checks(:,4) = cellfun(@double,checks(:,4),'UniformOutput',false);	% 1, 0 or NaN (not evaluable).
block = repmat({'distribution'},size(checks,1),1);
block(1:n_household_checks) = {'households'};
d.household = cell2table([checks,block],'VariableNames',{'check','value','tolerance','ok','where','block'});
d.verdict = struct('macro',block_verdict(d.aggregate.ok,d.aggregate.equation), ...
	'households',block_verdict(d.household.ok(1:n_household_checks),d.household.check(1:n_household_checks)), ...
	'distribution',block_verdict(d.household.ok(n_household_checks+1:end),d.household.check(n_household_checks+1:end)));
% Supremum norm of the actual Dynare equations, NOT of positive slacks or histogram weights.
% Keep the signed residual and its node separately for debugging. Nonfinite <> zero.
n = size(F,1);
peak = NaN(n,1);
signed = NaN(n,1);
where = repmat({'no grid nodes'},n,1);
node_index = NaN(n,1);
ok = NaN(n,1);
for k = 1:n
	[v,j] = worst(F(k,:),1:size(F,2));
	if ~isempty(j)
		node_index(k) = j;
		where{k} = node(j);
		signed(k) = v;
		if isreal(v) && isfinite(v)
			peak(k) = abs(v);
			ok(k) = double(peak(k)<=tol);
		else
			ok(k) = 0;
		end
	end
end
d.idiosyncratic = table((1:n)',hnames,peak,signed,node_index,where,tol*ones(n,1),ok, ...
	'VariableNames',{'eq','equation','max_abs_error','signed_residual','node_index','where','tolerance','ok'});
% A failed evaluation at any populated node must not be hidden by max's NaN convention.
d.max_household_residual = NaN;
d.worst_household_equation = find(isnan(peak) & ok==0,1);
if isempty(d.worst_household_equation) && ~isempty(peak) && all(isfinite(peak))
	[d.max_household_residual,d.worst_household_equation] = max(peak);
end
end

function text = block_verdict(ok,labels)
% OK, FAIL (with the failed rows) or partly not evaluated; never a silent pass.
ok = double(ok(:));
failed = labels(ok==0);
if ~isempty(failed)
	text = ['FAIL (' strjoin(failed,'; ') ')'];
elseif any(isnan(ok))
	text = 'OK where evaluated (some checks N/A)';
else
	text = 'OK';
end
end

function [value,where] = worst(values,index)
% Signed residual at the worst node. Flag the first unusable node instead of ignoring it.
value = [];
where = [];
if ~isempty(values)
	k = find(~isfinite(values) | imag(values)~=0,1);
	if isempty(k)
		[~,k] = max(abs(values));
	end
	value = values(k);
	where = index(k);
end
end

function [value,j] = smallest_margin(values)
% Nonfinite feasibility margins cannot be certified, even if other nodes look feasible.
j = find(~isfinite(values) | imag(values)~=0,1);
if isempty(j)
	[value,j] = min(values);
else
	value = values(j);
end
end

function print_ss_levels(M_,oo_het)
% As in Dynare's disp_steady_state: only declared aggregate endogenous variables, in order.
% Idiosyncratic choices are policies on a grid, not scalar steady-state levels.
fprintf('\nSTEADY-STATE RESULTS:\n\n');
names = M_.endo_names(1:M_.orig_endo_nbr);
width = max(cellfun(@length,names));
for k = 1:numel(names)
	fprintf('%-*s\t\t%g\n',width,names{k},oo_het.steady_state.agg.(names{k}));
end
end

function print_ss_diagnostics(d,title)
% Display only: no solver/preprocessor call. Preserve small residuals in scientific notation.
fprintf('\n%s\n',title);
fprintf('Residuals of the static equations: [Macro] signed residuals\n');
A = d.aggregate;
for k = 1:height(A)
	annotation = A.role{k};
	if d.search_index(k)>0
		annotation = sprintf('search(%d), %s',d.search_index(k),annotation);
	end
	if ~isempty(A.ha_moment{k})
		annotation = [annotation ', ' A.ha_moment{k}];
	end
	fprintf('Equation number %2d: %-32s : %+12.4e   %s  (tol %.1e; %s)\n', ...
		A.eq(k),A.equation{k},A.residual(k),status(A.ok(k)),A.tolerance(k),annotation);
end

Q = d.idiosyncratic;
fprintf('\nResiduals of the idiosyncratic equations: [Households]\n');
k = d.worst_household_equation;
if isempty(k)
	fprintf('Maximum absolute error on the policy grid: N/A (no evaluable grid)\n');
elseif ~isfinite(d.max_household_residual)
	fprintf('Maximum absolute error on the policy grid: undefined -- FAIL (invalid residual: %s at %s)\n', ...
		Q.equation{k},Q.where{k});
else
	fprintf('Maximum absolute error on the policy grid: %.4e  (equation %d: %s; %s; tol %.1e)  %s\n', ...
		d.max_household_residual,Q.eq(k),Q.equation{k},Q.where{k},Q.tolerance(k),status(Q.ok(k)));
end
for k = 1:height(Q)
	if isfinite(Q.max_abs_error(k))
		fprintf('Equation number %2d: %-32s : max |residual| = %.4e   %s  (%s)\n', ...
			Q.eq(k),Q.equation{k},Q.max_abs_error(k),status(Q.ok(k)),Q.where{k});
	else
		fprintf('Equation number %2d: %-32s : max |residual| unavailable  %s  (%s)\n', ...
			Q.eq(k),Q.equation{k},status(Q.ok(k)),Q.where{k});
	end
end
C = d.household;
fprintf('Binding policy nodes: %d / %d.\n',d.binding_policy_nodes,d.policy_nodes);
% On split Euler rows show the failing or empty set; the full signed breakdown is in d.household.
for k = 1:d.n_grid_checks
	if contains(C.check{k},' -- ') && ~isequal(C.ok(k),1)
		if isfinite(C.value(k)) && isreal(C.value(k))
			fprintf('  %s: max |residual| = %.4e  %s  (%s)\n',C.check{k},abs(C.value(k)),status(C.ok(k)),C.where{k});
		else
			fprintf('  %s: not evaluable  %s  (%s)\n',C.check{k},status(C.ok(k)),C.where{k});
		end
	end
end
fprintf('Inequality checks (maximum violation, zero when satisfied):\n');
for k = d.n_grid_checks+1:height(C)
	if ~strcmp(C.block{k},'households')
		break
	end
	if isfinite(C.value(k)) && isreal(C.value(k))
		fprintf('  %-52s %.4e  %s  (tol %.1e; %s)\n',C.check{k},max(0,-C.value(k)), ...
			status(C.ok(k)),abs(C.tolerance(k)),C.where{k});
	else
		fprintf('  %-52s undefined   %s  (%s)\n',C.check{k},status(C.ok(k)),C.where{k});
	end
end
fprintf('\n[Distribution] Stationary histogram (separate checks):\n');
for k = find(strcmp(C.block,'distribution'))'
	if ~isfinite(C.value(k)) || ~isreal(C.value(k))
		fprintf('  %-52s %12s  %s  (%s)\n',C.check{k},'undefined',status(C.ok(k)),C.where{k});
	else
		fprintf('  %-52s %+12.4e  %s  (limit %.1e; %s)\n',C.check{k},C.value(k), ...
			status(C.ok(k)),C.tolerance(k),C.where{k});
	end
end
for k = 1:numel(d.not_evaluable)
	fprintf('  NOT EVALUATED: %s\n',d.not_evaluable{k});
end
fprintf('Verdict -- macro: %s | households: %s | distribution: %s\n', ...
	d.verdict.macro,d.verdict.households,d.verdict.distribution);
end

function text = status(ok)
if isnan(ok)
	text = 'N/A';
elseif ok
	text = 'OK';
else
	text = 'FAIL';
end
end
