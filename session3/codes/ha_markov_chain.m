function income = ha_markov_chain(values,transition)
% Dauphine QEA -- Heterogeneity. Gauthier Vermandel, Universite Paris Dauphine-PSL.
% Describe an exogenous finite-state income process, independently of the HA solve.
% values(j): labor efficiency in state j.
% transition(j,k): probability of state k tomorrow, conditional on state j today.
% This function validates the calibration and computes invariant population shares.
% It does not solve households, choose prices, or change the supplied calibration.
values = values(:);
n = numel(values);
if n>=2 && all(isfinite(values)) && all(values>0)	% Check the required condition
else
	error(['Provide at least two strictly positive efficiency values.']);
end
if isequal(size(transition),[n n]) ...
		&& all(isfinite(transition(:))) ...
		&& all(transition(:)>=0) ...
		&& all(transition(:)<=1)	% Check the required condition
else
	error(['The transition matrix must be square and contain probabilities.']);
end
if max(abs(sum(transition,2)-1))<1e-12	% Check the required condition
else
	error(['Each row of the transition matrix must sum to one.']);
end
if all(diff(values)>0)	% Check the required condition
else
	error(['Efficiency values must be strictly increasing, in the same order as transition rows/columns.']);
end
% pi solves P'*pi = pi, with sum(pi)=1. Replace one redundant equation.
A = transition'-eye(n);
A(end,:) = 1;
b = zeros(n,1);
b(end) = 1;
if rcond(A)>1e-12	% Check the required condition
else
	error(['The income chain must have a unique invariant distribution.']);
end
pi = A\b;
if min(pi)>0 && norm(transition'*pi-pi,Inf)<1e-12	% Check the required condition
else
	error(['Every declared income state must have strictly positive stationary mass.']);
end
% Return a named object: there is no automatic lookup of a variable named Pi_e.
income = struct('values',values,'transition',transition, ...
	'shares',pi,'mean',pi'*values);
end
