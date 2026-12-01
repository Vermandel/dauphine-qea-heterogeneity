% M2 QEA, Paris-Dauphine PSL — Gauthier Vermandel.
% Representative household, sticky wages.
% Run: dynare rank_wages noclearall  (Dynare 7.2).
% Calibration, equations, stationary equilibrium, then aggregate dynamics.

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
	AC	% Real goods used by price adjustment; zero in the wage model.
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
	vphi	% Scale of the common wage index.
	kw	% Wage Phillips slope.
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
% Fix stationary z=Y=N=C=1; zero wage inflation gives vphi=1/muw.
vphi = 1/muw;	% Analytical calibration: 0.9, as in the wage HANK model.
kw = 0.1;	% epsilon_w/theta_w, with epsilon_w=10 and theta_w=100.
phi = 1.5;	% Response to goods-price inflation, not wage inflation.
Bbar = 5.6;	% Amount of public debt, in units of quarterly baseline Y.
rbar = 0.005;	% Net quarterly steady-state real interest rate.
rho_z = 0.9;	% Productivity persistence.
rho_m = 0.61;	% Monetary-disturbance persistence.
rho_G = 0.8;	% Public-purchases persistence.
rho_T = 0.8;	% Transfer persistence.
funding = 1;	% Change to 0 in a copy for debt-financed innovations.
psi = 0.1;	% Debt-feedback coefficient.
beta = 1/(1+rbar);	% Patience matches the stationary real return.
% Unlike HANK, the representative Euler equality gives beta directly; no root search.

% 2. THE ECONOMIC MODEL -- the equations of this economy.

model;
	[name='Production']
	Y = z*N;
	[name='Profits net of real adjustment costs']
	Div = Y-w*N-AC;
	[name='Real price-adjustment costs']
	AC = 0;
	[name='Aggregate consumption']
	C = Y-G;
	[name='Common union MRS index']
	mrs = vphi*N^nu*C^sigma;
	[name='Flexible goods prices']
	w = z;
	[name='Nonlinear wage Phillips curve']
	(1+piw)*piw = (N(+1)/N)/(1+r(+1))*(1+piw(+1))*piw(+1)+kw*(mrs-w/muw);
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
	1 = beta*(1+r(+1))*C(+1)^(-sigma)*C^sigma;
	[name='Log productivity']
	log(z) = rho_z*log(z(-1))+eps_z;
	[name='Monetary policy innovation']
	v = rho_m*v(-1)+eps_m;
	[name='Government purchases']
	G = rho_G*G(-1)+eps_G;
	[name='Equal transfer']
	Tr = rho_T*Tr(-1)+eps_T;
end;

% 3. REPRESENTATIVE-HOUSEHOLD STEADY STATE -- beta = 1/(1+rbar) matches the return.
initval;
	Y = 1;
	N = 1;
	w = 1;
	C = 1;
	pi = 0;
	piw = 0;
	i = rbar;
	r = rbar;
	mrs = 1/muw;
	Tax = rbar*Bbar;
	B = Bbar;
	G = 0;
	Tr = 0;
	v = 0;
	z = 1;
	AC = 0;
	Div = Y-w*N;
end;
steady;
check;

% 4. AGGREGATE DYNAMICS -- first-order responses to each innovation.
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

% 5. EXERCISES -- keep the benchmark responses in memory.
rank = struct('irfs',oo_.irfs, ...
	'beta',M_.params(strcmp(M_.param_names,'beta')));
% Write your calculations below; optional plots belong in a separate .m file.
