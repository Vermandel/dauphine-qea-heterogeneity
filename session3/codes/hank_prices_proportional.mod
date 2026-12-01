% M2 QEA, Paris-Dauphine PSL — Gauthier Vermandel.
% Sticky prices, efficiency-proportional dividends.
% Run: dynare hank_prices_proportional noclearall  (Dynare 7.2).
% Calibration, equations, stationary equilibrium, then aggregate dynamics.
% Four local HA helpers are needed only by the HANK models.

heterogeneity_dimension households;
var(heterogeneity=households)
	c	% Household consumption.
	a	% End-of-period household assets.
;
varexo(heterogeneity=households)
	e	% Individual earnings efficiency.
;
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
	beta	% Household discount factor; calibrated in HANK.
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

% 2. IDIOSYNCRATIC CALIBRATION -- no equilibrium solve in this section.
% Efficiency 0.5 or 1.5, each state persisting with probability 0.95:
% the invariant shares are one half each, so mean efficiency is one.
% Explicit translation into a Markov object; this local helper is NOT Dynare syntax.
income = ha_markov_chain([0.5;1.5],[0.95,0.05;0.05,0.95]);

% 3. INITIAL VALUE -- separate from the economic calibration.
% beta is only the starting value. It changes until the bond market clears.
beta = 0.987;	% Starting value inside the search bracket.

% 4. THE ECONOMIC MODEL -- the equations of this economy.
model(heterogeneity=households);
	[name='Household Euler inequality and borrowing limit']
	1 = beta*(1+r(+1))*c^sigma*c(+1)^(-sigma) _|_ a >= 0;
	[name='Household budget']
	c+a = (1+r)*a(-1)+(w*N-Tax)*e+Tr+Div*e;
end;

model;
	[name='Production']
	Y = z*N;
	[name='Profits net of real adjustment costs']
	Div = Y-w*N-AC;
	[name='Real price-adjustment costs']
	AC = epsilonp/(2*kp)*pi^2*Y;
	[name='Aggregate consumption']
	C = SUM(c);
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
	[name='Asset market clearing']
	B = SUM(a);
	[name='Log productivity']
	log(z) = rho_z*log(z(-1))+eps_z;
	[name='Monetary policy innovation']
	v = rho_m*v(-1)+eps_m;
	[name='Government purchases']
	G = rho_G*G(-1)+eps_G;
	[name='Equal transfer']
	Tr = rho_T*Tr(-1)+eps_T;
end;

% 5. CLOSED-FORM AGGREGATES AT A TRIAL BETA -- as in Session 2's steady_state_model.
% These formulas are re-evaluated at EVERY discount factor tried by the solver.
% Only the bond-market condition still requires a numerical root.
% vphi is already calibrated; rbar and Bbar are fixed targets, not search variables.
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
	% Dynare 7.2 adapter: the two SUM moments are still UNCOMPUTED here.
	% Never set them equal to C or B. The HA solver computes their actual values.
	yagg = repmat(NaN,2,1);
end;

% 6. NUMERICAL REPRESENTATION
% Nodes represent possible states
grids = ha_asset_grids(	0, ...	% Borrowing limit: lower bound of both asset grids.
						100, ...	% Upper asset bound (numerical, not an economic constraint).
						120, ...	% Number of asset nodes for household policies.
						600, ...	% Number of asset nodes for the stationary distribution.
						0.1);		% Log-spacing shift: more nodes near the borrowing limit.
% Session 2 searches r. Here r and B are fixed, and beta clears the bond market.
clear search;
search(1) = struct('parameter','beta','equation','Asset market clearing','bracket',[0.982,0.992]);

% 7. STATIONARY EQUILIBRIUM.
% At each trial beta, households start from the model's own equations, with 90%
% of inherited assets retained: a numerical seed, not a saving rule. The default
% a = a(-1) leads to a false time-iteration fixed point in this HANK case.
% Dynare then solves the Euler condition and the distribution; the search clears
% the bond market.
[oo_.heterogeneity,M_.params,ss_report] = ...
	ha_stationary_equilibrium(M_,options_.heterogeneity,income,grids,search, ...
	{'Asset market clearing'},0.9);
fprintf('\nCalibrated beta = %.10f\n',M_.params(strcmp(M_.param_names,'beta')));

% 8. AGGREGATE DYNAMICS -- first-order responses to each innovation.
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
heterogeneity_solve(truncation_horizon=300);
heterogeneity_simulate(irf=80,nograph,noprint);

% 9. CLASSROOM IRFs -- one figure per positive innovation, no additional solve.
verbatim;
irfSS = oo_.heterogeneity.steady_state.agg;
irfShocks = {'eps_m','eps_z','eps_G','eps_T'};
irfTitles = {'Monetary tightening: +25 bp','Productivity: +1 log percent', ...
	'Public purchases: +1% of steady output','Transfers: +1% of steady output'};
irfVars = {'Y','C','pi','w','N','i','r','Div','Tax'};
irfLabels = {'Output (% of steady Y)','Consumption (% of steady C)','Price inflation (qtr pp)', ...
	'Real wage (% of steady w)','Hours (% of steady N)','Nominal rate (qtr pp)', ...
	'Real return (qtr pp)','Profits (% of steady Y)','Taxes (% of steady Y)'};
% Divide quantities by their own steady values, flows by steady Y, rates by one.
irfBase = [irfSS.Y,irfSS.C,1,irfSS.w,irfSS.N,1,1,irfSS.Y,irfSS.Y];
irfQ = 0:31;                              % MATLAB entry 1 is the shock quarter.
for js = 1:numel(irfShocks)
	irfName = ['Sticky prices, proportional dividends | ' irfTitles{js}];
	figure('Name',irfName,'NumberTitle','off','Color','w','Position',[100 80 1000 675]);
	for jv = 1:numel(irfVars)
		irfKey = [irfVars{jv} '_' irfShocks{js}];
		irfPath = zeros(size(irfQ));          % Dynare can omit an exactly zero IRF.
		if isfield(oo_.irfs,irfKey)
			irfPath = oo_.irfs.(irfKey);
		end
		subplot(3,3,jv);
		plot(irfQ,100*irfPath(irfQ+1)/irfBase(jv),'Color',[0.07 0.23 0.53],'LineWidth',1.8);
		yline(0,':','Color',[0.45 0.45 0.45]);
		title(irfLabels{jv},'FontSize',11);
		xlim([irfQ(1) irfQ(end)]);
		grid on;
		if jv > 6
			xlabel('Quarter');
		end
	end
	sgtitle(irfName,'FontWeight','bold');
end
clear irfSS irfShocks irfTitles irfVars irfLabels irfBase irfQ js jv irfName irfKey irfPath
end;

% 10. EXERCISES -- keep this equilibrium in memory before running another model.
price_proportional = struct('irfs',oo_.irfs, ...
	'steady',oo_.heterogeneity.steady_state, ...
	'beta',M_.params(strcmp(M_.param_names,'beta')));
% Write exercise calculations below. Any extra exercise plots are optional.
