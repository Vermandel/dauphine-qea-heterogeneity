# Chapter 3 — Building HANK: student code

Gauthier Vermandel — M2 Quantitative Economics, Université Paris Dauphine–PSL.

These files accompany the Chapter 3 handout and compact slides. The handout contains the exercises.

## Software and download

Use MATLAB with **Dynare 7.2** on its path (not 7.0). Place the accompanying code files together in one writable folder selected as MATLAB's Current Folder. Keep their names and use copies when changing a model.

| For | Files |
|---|---|
| One-asset HANK | `hank_prices.mod` (sticky prices, uniform dividends), `hank_wages.mod` (sticky wages), and the four helpers `ha_markov_chain.m`, `ha_asset_grids.m`, `ha_policy_guess.m`, `ha_stationary_equilibrium.m` (identical to Chapter 2) |
| Representative households | `rank_wages.mod` (Exercise 4); `rank_prices.mod` (sticky-price benchmark cited in the handout) |
| Exercise 1 | `exercise1_transfer_mpc.m` (uses the solved sticky-price workspace) |
| Cash-payment experiment | `intertemporal_mpcs.m`; optional `plot_intertemporal_mpcs.m` |
| Optional replication source | `hank_prices_proportional.mod` (efficiency-proportional dividends). Not an exercise and not needed for any of them. |

Each HANK model computes its own stationary equilibrium (the discount factor that clears the bond market) and then its aggregate dynamics. As in Chapter 2, read the aggregate steady-state levels and the signed residual of each numbered equation. For households, start with “Maximum absolute error on the policy grid”: the largest absolute equation residual across all income and asset nodes, with the equation, node and tolerance. Inequality violations and the distribution are listed separately. On the validation computer one HANK run took about 7 minutes; this is not a classroom guarantee.

## Reading the four baseline figures

The three one-asset HANK files show a figure for each positive innovation after the solve. Each panel starts at quarter 0 and shows the first 32 of 80 responses. The monetary figure shows the simulated **+25 bp tightening**. Negate those responses once for the −25 bp easing in the handout. The other figures show +1 log percent productivity and purchases or transfers of 1% of steady output. Quantities are in percent of their own steady levels, profits and taxes in percent of steady output. Price inflation, wage inflation (sticky-wage model) and interest rates are changes in quarterly percentage points, not annualized rates. The plotting block reads `oo_.irfs` and leaves the exercise structures unchanged. Extra exercise plots remain optional.

As in Chapter 2, read the analytical aggregates in `steady_state_model` and the market condition and bracket in `search(1) = struct(...)` before running the model. The equilibrium helper prints its diagnostic by block and its residuals.

## Four exercises

1. **Transfer IRFs and the marginal propensity to consume (p. 12).** Run the sticky-price baseline once. While it is still the current model, enter the lines from the handout or use:

   ```matlab
   dynare hank_prices noclearall     % skip if this is already the current model
   exercise1_transfer_mpc
   ```

   Compare the two rows at impact (entry 1) and over quarters 0–3 (entries 1–4). Row 1 uses the level consumption and gross uniform-transfer responses to `eps_T`, **not** the purchases shock `eps_G`. Divide sums over the first year; the government makes repeated payments because `rho_T = 0.8`. With `funding = 1`, taxes, income and prices respond. Row 2 uses column 1 of the household transfer Jacobian: one euro today, with other input paths fixed. The table is in euros per euro; multiply by 100 for cents. Keep `J` and `price_uniform` for the household Jacobian (handout p. 15, slide 31). There the three-line comparison uses the impact and first-year household MPC and the equilibrium output gain per euro of public purchases; Exercise 3 extends the latter to quarters 0–19. Keep `cash_prices` for the final cash-payment comparison. No second solve or calibration change.
2. **Monetary transmission (p. 23).** Reuse `price_uniform`, and run `dynare hank_wages noclearall` once if `wage` is not already in memory. Negate the stored positive 25 bp innovation to study an easing. Compare inflation, check rate timing and distinguish income before and after tax.
3. **Productivity and public purchases (p. 24).** Reuse `price_uniform` and `wage`. Inspect the positive productivity and purchases responses. Use column vectors; supply zeros for any omitted exactly-zero field before checking market clearing.
4. **Deficit financing (p. 25).** Keep `wage` and run `dynare rank_wages noclearall` for the representative household. On separate copies of the two wage models set `funding = 0` and save their results as `wage_debt` and `rank_debt` (handout instructions). Compare tax and debt financing without overwriting the baselines.

## Revisiting the one-off payment

The closing section extends the household-block calculation to two assets. To recover the one-asset numbers in cents, even after running a different model:

```matlab
disp(100*[cash_prices(1),cash_prices(2),sum(cash_prices(1:4))]);
```

`intertemporal_mpcs` and the optional `plot_intertemporal_mpcs(impc)` give a longer profile for the **currently solved** household block. The two-asset replication is not required for the four exercises.
