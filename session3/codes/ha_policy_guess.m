function [policy,report] = ha_policy_guess(M_,ss,p,assets,efficiency,asset_retention)
% Dauphine QEA -- Heterogeneity. Gauthier Vermandel, Universite Paris Dauphine-PSL.
% Starting household policies derived from the equations declared in the .mod.
% No formula is written here: the helper evaluates the residuals and Jacobian
% that Dynare generated from model(heterogeneity=households).
%
% The default starting balance sheet is a = a(-1). An optional retention in
% [0,1] shrinks starting assets toward the borrowing limit (e.g. 0.9 for HANK).
% This is only a numerical seed, not an economic saving rule or a solved Euler.
% The Euler condition is the only household equation in t+1:
% it needs tomorrow's policy, which is precisely what Dynare solves afterwards.
% At each node (e,a), starting assets are fixed; the budget and intratemporal
% conditions such as labor supply -- are solved for the other choices by Newton.
% Baseline: c = r*a+w*e, the income flow of a household that neither saves nor
% dissaves. This is a starting point at each trial price, not the solution.
%
% Called by ha_stationary_equilibrium at each trial parameter; default retention is 1.
% M_: Dynare model. ss: trial aggregates. p: UPDATED parameters at this trial.
% assets: row of asset nodes. efficiency: column of idiosyncratic states e.
% policy: one e-by-a array per household variable declared in the .mod.
% report: largest residual of the equations used, and their names.
% Choices other than assets must be strictly positive (consumption, hours).

if nargin<6
	asset_retention = 1;
end
validateattributes(asset_retention,{'numeric'},{'scalar','real','finite','>=',0,'<=',1});

H = M_.heterogeneity(1);
n = H.endo_nbr;	% Household variables, Dynare auxiliaries included.
names = H.endo_names;
declared = 1:H.orig_endo_nbr;	% Variables of the .mod come first.
auxiliary = H.orig_endo_nbr+1:n;	% Lead substitutes and borrowing-limit multipliers.
state = H.state_var(:)';	% Variables inherited from t-1.
if isequal(names(state),{'a'})	% Check the supported balance sheet
else
	error('HA:GuessScope','The initializer expects one household state named a.');
end
choice = setdiff(declared,state);	% Choices solved at each node: c, hours...

% Equations usable without tomorrow's policy, read from Dynare's Jacobian pattern.
% Household leads and auxiliaries identify the Euler/complementarity block.
rows = double(H.dynamic_g1_sparse_rowval(:));
columns = double(H.dynamic_g1_sparse_colval(:));
forward = [n+auxiliary,2*n+(1:n)];	% Current auxiliaries and every household lead.
used = setdiff(1:n,rows(ismember(columns,forward)));	% Budget and intratemporal conditions.
if numel(used)==numel(choice)	% Check a square system in the remaining choices
else
	error('HA:GuessSystem',['With starting assets fixed, %d household equation(s) remain for %d choice(s). ' ...
		'Extend ha_policy_guess for this model.'],numel(used),numel(choice));
end

% Trial aggregates and UPDATED parameters, in Dynare's order.
params = M_.params;
for k = 1:M_.param_nbr
	params(k) = p.(M_.param_names{k});
end
y = NaN(M_.endo_nbr,1);	% Aggregation auxiliaries (SUM) stay undetermined.
for k = 1:M_.orig_endo_nbr
	y(k) = ss.(M_.endo_names{k});
end
y = repmat(y,3,1);	% Same aggregates at t-1, t and t+1.
x = zeros(M_.exo_nbr,1);	% No aggregate innovation.
residual = str2func([M_.fname '.dynamic_het1_resid']);
jacobian = str2func([M_.fname '.dynamic_het1_g1']);

% Solve node by node; each solution starts the Newton steps at the next node.
assets = assets(:)';
efficiency = efficiency(:);
values = zeros(numel(efficiency),numel(assets),numel(declared));
largest = 0;
for i_e = 1:numel(efficiency)
	z = ones(numel(choice),1);	% Positive starting values at the first node.
	for i_a = 1:numel(assets)
		yh = NaN(3*n,1);	% Leads and auxiliaries are not needed here.
		yh(state) = assets(i_a);	% Inherited assets a(-1).
		yh(n+state) = asset_retention*assets(i_a)+(1-asset_retention)*assets(1);	% Starting assets.
		[z,gap] = newton(z);
		values(i_e,i_a,choice) = reshape(z,1,1,[]);
		values(i_e,i_a,state) = yh(n+state);
		largest = max(largest,gap);
	end
end
policy = struct;
for k = declared
	policy.(names{k}) = values(:,:,k);
end
report = struct('max_residual',largest,'equations',{equation_names(H,used)});

	function [z,gap] = newton(z)
		% Newton steps on the retained equations; halve a step that leaves c or hours <= 0.
		[F,J] = equations(z);
		for iteration = 1:50
			gap = max(abs(F));
			if gap<=1e-6	% A starting point: Dynare's usual steady-state accuracy is enough.
				return
			end
			step = -J\F;
			shrink = 1;
			improved = false;
			while ~improved && shrink>1e-8
				trial = z+shrink*step;
				if all(trial>0)
					[F_trial,J_trial] = equations(trial);
					improved = all(isfinite(F_trial)) && isreal(F_trial) && norm(F_trial)<(1-1e-4*shrink)*norm(F);
				end
				shrink = shrink/2;
			end
			if improved	% Check that a positive step reduced the residuals
			else
				error('HA:GuessNode',['No positive solution of the retained household equations ' ...
					'at a=%g, e=%g. Check prices, transfers and a_bar.'],assets(i_a),efficiency(i_e));
			end
			z = trial;
			F = F_trial;
			J = J_trial;
		end
		error('HA:GuessNode','Newton steps did not converge at a=%g, e=%g.',assets(i_a),efficiency(i_e));
	end

	function [F,J] = equations(z)
		% Retained household equations and their Jacobian with respect to the choices.
		yh(n+choice) = z;
		F = residual(y,x,params,[],yh,efficiency(i_e),[]);
		F = F(used);
		G = jacobian(y,x,params,[],yh,efficiency(i_e),[], ...
			H.dynamic_g1_sparse_rowval,H.dynamic_g1_sparse_colval,H.dynamic_g1_sparse_colptr);
		J = full(G(used,n+choice));
	end
end

function labels = equation_names(H,used)
% Names of the household equations used, read from their [name=...] tags.
tags = H.equations_tags;
labels = cell(1,numel(used));
for k = 1:numel(used)
	match = cellfun(@(row) isequal(row,used(k)),tags(:,1)) & strcmp(tags(:,2),'name');
	if any(match)
		labels{k} = tags{find(match,1),3};
	else
		labels{k} = sprintf('household equation %d',used(k));
	end
end
end
