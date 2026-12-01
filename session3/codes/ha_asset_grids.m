function grids = ha_asset_grids(lower,upper,n_policy,n_distribution,shift)
% Dauphine QEA -- Heterogeneity. Gauthier Vermandel, Universite Paris Dauphine-PSL.
% Numerical representation, NOT economic calibration and NOT a population size.
% Both grids span [lower,upper]. They approximate a continuous asset state.
% policy: nodes where consumption/saving decisions are solved.
% distribution: nodes carrying population masses (usually a finer grid).
validateattributes(lower,{'numeric'},{'scalar','real','finite'});
validateattributes(upper,{'numeric'},{'scalar','real','finite','>',lower});
validateattributes(n_policy,{'numeric'},{'scalar','integer','>=',3});
validateattributes(n_distribution,{'numeric'},{'scalar','integer','>=',3});
% Log spacing concentrates nodes near the borrowing limit, where policies bend.
% The positive shift permits logarithms at the lower endpoint. It changes only
% spacing, never the borrowing limit. The four-argument default is unchanged.
% Optional fifth argument: 0.1 reproduces the nominal lab's node spacing.
if nargin<5
	shift = 0.2;
end
validateattributes(shift,{'numeric'},{'scalar','real','finite','positive'});
grids.policy = lower+logspace(log10(shift),log10(upper-lower+shift),n_policy)-shift;
grids.distribution = lower+logspace(log10(shift),log10(upper-lower+shift),n_distribution)-shift;
grids.policy([1 end]) = [lower upper];
grids.distribution([1 end]) = [lower upper];
end
