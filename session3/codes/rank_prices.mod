% Session 3, Figure 4: representative household, sticky goods prices.
% Run in a local folder: dynare rank_prices noclearall  (Dynare 7.2).
% The price, wage, policy and fiscal blocks are those of hank_prices.mod.
% The household owns all firms and holds B; goods clearing incorporates
% its budget once profits and the government's budget are substituted.

var
	Y	% Output.
	N	% Common labor hours.
	w	% Real wage per efficiency unit.
	C	% Aggregate consumption.
	pi	% Goods-price inflation.
	piw	% Nominal-wage inflation.
	i	% Nominal rate on newly issued public bonds.
	r	% Realized real return on inherited bonds.
	mrs	% Common wage-setting index.
	Tax	% Aggregate taxes.
	B	% End-of-period public debt.
	G	% Public purchases.
	Tr	% Uniform household transfers.
	v	% Monetary policy disturbance.
	z	% Aggregate productivity, equal to one at the steady state.
	Div	% Profits net of real price-adjustment costs.
	AC	% Real goods used by price adjustment.
;
varexo
	eps_z	% Productivity innovation.
	eps_m	% Nominal policy innovation.
	eps_G	% Public-purchases innovation.
	eps_T	% Uniform-transfer innovation.
;
parameters
	beta	% Representative-household discount factor.
	sigma	% Inverse intertemporal elasticity.
	nu	% Inverse Frisch elasticity of the common wage index.
	muw	% Desired gross wage markup.
	epsilonp	% Elasticity of substitution across differentiated goods.
	mup	% Desired gross goods markup in the sticky-price model.
	vphi	% Scale of the common wage index.
	kp	% Price Phillips slope.
	phi	% Taylor response to goods-price inflation.
	Bbar	% Stationary public-debt target.
	rbar	% Stationary quarterly real-return target.
	rho_z	% Productivity persistence.
	rho_m	% Monetary-disturbance persistence.
	rho_G	% Public-purchases persistence.
	rho_T	% Transfer persistence.
	funding	% Share of primary expansion financed contemporaneously.
	psi	% Tax response to inherited debt deviations.
;

% 1. ECONOMIC CALIBRATION -- preferences, rigidities, policy rules, shocks.
sigma = 1;	% Inverse intertemporal elasticity.
nu = 1;	% Inverse Frisch elasticity of the common wage index.
muw = 10/9;	% Gross desired wage markup, common to all cases.
epsilonp = 10;	% Common classroom monopoly elasticity.
mup = epsilonp/(epsilonp-1);	% Desired gross goods markup in the sticky-price model.
% Fix stationary z=Y=N=C=1; invert wage setting to calibrate the scale.
% In general: vphi = z^(1-sigma)/(mup*muw*N^(nu+sigma)) at the target.
vphi = 1/(mup*muw);	% Analytical calibration: 0.81, not a numerical search.
kp = 0.1;	% epsilonp/kappa_p; implied price-adjustment coefficient kappa_p=100.
phi = 1.5;	% Response to goods-price inflation, not wage inflation.
Bbar = 5.6;	% Amount of public debt, in units of quarterly baseline Y.
rbar = 0.005;	% Net quarterly steady-state real interest rate.
rho_z = 0.9;	% Productivity persistence.
rho_m = 0.61;	% Monetary-disturbance persistence.
rho_G = 0.8;	% Public-purchases persistence.
rho_T = 0.8;	% Transfer persistence.
funding = 1;	% Change to 0 in a copy for debt-financed innovations.
psi = 0.1;	% Debt-feedback coefficient.
beta = 1/(1+rbar);	% Unconstrained stationary Euler equation at the common return.

% 2. ECONOMIC MODEL. Profits are income, but their allocation among households
% cannot redistribute resources when there is only one household.
model;
	[name='Production']
	Y = z*N;
	[name='Profits net of real adjustment costs']
	Div = Y-w*N-AC;
	[name='Real price-adjustment costs']
	AC = epsilonp/(2*kp)*pi^2*Y;
	[name='Goods market clearing']
	C = Y-G-AC;
	[name='Common union MRS index']
	mrs = vphi*N^nu*C^sigma;
	[name='Nonlinear price Phillips curve']
	(1+pi)*pi = (Y(+1)/Y)/(1+r(+1))*(1+pi(+1))*pi(+1)+kp*(w/z-1/mup);
	[name='Flexible nominal wages']
	w = muw*mrs;
	[name='Gross real-wage identity']
	1+piw = (1+pi)*w/w(-1);
	[name='Taylor rule']
	i = rbar+phi*pi+v;
	[name='Realized real bond return']
	1+r = (1+i(-1))/(1+pi);
	[name='Government budget']
	B = (1+r)*B(-1)+G+Tr-Tax;
	[name='Contemporaneous financing and debt feedback']
	Tax = r*B(-1)+funding*(G+Tr)+psi*(B(-1)-Bbar);
	[name='Representative household Euler equation']
	1 = beta*(1+r(+1))*C^sigma*C(+1)^(-sigma);
	[name='Log productivity']
	log(z) = rho_z*log(z(-1))+eps_z;
	[name='Monetary policy innovation']
	v = rho_m*v(-1)+eps_m;
	[name='Government purchases']
	G = rho_G*G(-1)+eps_G;
	[name='Equal transfer']
	Tr = rho_T*Tr(-1)+eps_T;
end;

% 3. STEADY STATE -- same aggregate targets as the sticky-price HANK.
steady_state_model;
	Y = 1;
	N = 1;
	w = 1/mup;
	C = Y;
	pi = 0;
	piw = 0;
	i = rbar;
	r = rbar;
	mrs = vphi*N^nu*C^sigma;
	B = Bbar;
	G = 0;
	Tr = 0;
	Tax = r*B;
	v = 0;
	z = 1;
	AC = 0;
	Div = Y-w*N-AC;
end;
steady;
check;

% 4. FIRST-ORDER DYNAMICS -- the stored eps_m IRF is a tightening.
shocks;
	var eps_z;	% Log aggregate productivity.
	stderr 0.01;	% One log percent productivity innovation.
	var eps_m;	% Nominal policy disturbance.
	stderr 0.0025;	% Positive policy disturbance, 25 basis points.
	var eps_G;	% Public purchases.
	stderr 0.01;	% One percent of steady-state quarterly output.
	var eps_T;	% Uniform transfers.
	stderr 0.01;	% Same aggregate size as the spending innovation.
end;
stoch_simul(order=1,irf=80,nograph,noprint);
rank_price = struct('irfs',oo_.irfs, ...
    'beta',M_.params(strcmp(M_.param_names,'beta')));
