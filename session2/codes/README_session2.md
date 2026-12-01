# Chapter 2 — Heterogeneous-Agent RBC: student code

Gauthier Vermandel — M2 Quantitative Economics, Université Paris Dauphine–PSL.

These files accompany the Chapter 2 handout and compact slides. The handout contains the exercises.

## Software and download

Use MATLAB with **Dynare 7.2** on its search path (7.1 is the minimum for the heterogeneous-agent syntax; do not use 7.0). Extract the [course ZIP](../../README.md), then set MATLAB's Current Folder to the writable `session2/codes` directory. Keep the filenames unchanged. Dynare writes generated code and logs there. No MAT file, dataset or LaTeX source is needed.

| File | Purpose |
|---|---|
| `ha_rbc_steady.mod` | Starting model for the stationary-equilibrium exercises |
| `ha_rbc.mod` | Same stationary HA economy, with a slightly wider search interval |
| `rank_rbc.mod` | Representative-agent RBC benchmark |
| `ha_markov_chain.m` | Builds the income Markov chain |
| `ha_asset_grids.m` | Builds the policy and distribution grids |
| `ha_policy_guess.m` | Starting household policies built from the model's own equations |
| `ha_stationary_equilibrium.m` | Solves households and the distribution, then clears the named market(s) |
| `ha_labor_trial.m` | Exercise 6: household gaps at a given trial pair (r, L), not an equilibrium |

## 1. The stationary economy

```matlab
dynare ha_rbc_steady noclearall
s = oo_.heterogeneity.steady_state;
s.agg            % aggregates
```

The model fixes patience and searches the return `r` that clears the capital market. The console shows each trial rate and its market gap: this is a numerical search, not a time path.

## 2. Reading the steady-state diagnostics

Every solve prints the aggregate steady-state levels and checks the macro, household and distribution blocks automatically:

- **[Macro]** every aggregate equation with its signed residual (left side minus right side), the household sum it uses (`SUM(a)`, `SUM(c)`, …), whether the search targets it, and its tolerance. Untargeted equations are checked, not imposed: a small residual does not prove that an equation is redundant.
- **Households:** “Maximum absolute error on the policy grid” reports the largest absolute equation residual across all income and asset nodes, with the equation, node and tolerance. Read the inequality violations separately: positive slack is not an error.
- **[Distribution]** total mass, negative weights, one-step stationarity and mass on the top asset node.

If the search fails, the same block describes the last candidate evaluated, labelled *NOT an equilibrium*, and the original error is then raised. The block is also stored in `ss_report.diagnostics`.

## 3. Exercises

Copy `ha_rbc_steady.mod` under a new name before each change and keep the four helpers unchanged. To compare variants, keep each equilibrium in a separate structure in memory and run with `noclearall`. The handout guides the changes to income risk, fiscal financing and, later, aggregate productivity; you write those extensions yourself.

For Exercise 6, keep `ha_labor_trial.m` beside your own copy `ha_rbc_labor_student.mod`, as described in the handout.

`rank_rbc.mod` runs on its own: `dynare rank_rbc noclearall`. With `-DR_HA=<rate>` it reproduces a given stationary return with a different discount factor.
