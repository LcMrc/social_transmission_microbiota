# When and how does social transmission shape host microbiota diversity?

Code to reproduce the figures of

> Marrec L, Lehtinen S. When and how does social transmission shape host microbiota diversity? *[Journal, year, DOI to be added.]*

The model is a neutral model of microbiota assembly: hosts acquire microbes from a shared environmental pool (immigration) and exchange them along a social contact network (transmission). Within each host, microbes divide and die, with division slowing as the host fills up. The model is simulated exactly with the Gillespie algorithm and compared with analytical predictions for the inverse Simpson index (see the Supplementary Information of the paper).

## Requirements

- MATLAB. The results in the paper were obtained with MATLAB R2023b.
- Parallel Computing Toolbox (optional). The simulation scripts use `parfor`, which runs in parallel with the toolbox and serially without it. Each simulation job sets its own random seed, so results do not depend on the number of workers.

No other toolbox is needed.

## Repository structure

| Folder | Content | Figure |
|---|---|---|
| `common/` | Simulation engines, event-rate functions, Hill numbers, network generators | — |
| `fig2ABC_without_transmission/` | Complete network without transmission | Figure 2A–C |
| `fig2DEF_with_transmission/` | Complete network with transmission | Figure 2D–F, Figure S1 |
| `fig3_number_of_contacts/` | Barabási–Albert networks | Figure 3A–B, Figure S2 |
| `fig4_clusters/` | Clustered networks | Figure 4A–C, Figure S3 |

Each figure folder contains:

- `simulate_*.m`: runs the stochastic simulations and saves the results in `results/`;
- `plot_*.m`: reads `results/` and saves the figure panels as PDF files in `figures/`;
- the functions computing the analytical predictions shown as lines, where the figure has them.

The scripts add `common/` to the MATLAB path themselves and can be run from any folder.

### `common/`

| File | Role |
|---|---|
| `Assembly_complete.m` | Gillespie simulation on the complete network (Figure 2) |
| `Assembly_network.m` | Gillespie simulation on any contact network given by its adjacency matrix (Figures 3 and 4) |
| `total_*_rate.m`, `host_*_rate.m`, `species_*_rate.m`, `pick_event.m`, `sampling_time.m` | Event rates and random draws used by the engines |
| `hill_diversity.m` | Alpha, beta and gamma diversity (Hill numbers, multiplicative partition with equal host weights) |
| `theory_network.m` | Identity probabilities on any network; used to set the burn-in of network simulations |
| `barabasi_albert_graph.m` | Preferential-attachment networks |
| `planted_partition_graph.m`, `random_regular_graph.m`, `ring_lattice.m` | Clustered networks |

## Reproducing the figures

The `results/` folders contain the simulation results used in the paper, so the figures can be redrawn without rerunning the simulations:

```matlab
run fig2ABC_without_transmission/plot_fig2ABC.m
run fig2DEF_with_transmission/plot_fig2DEF.m
run fig3_number_of_contacts/plot_fig3.m
run fig4_clusters/plot_fig4.m
```

The plotting scripts take a few seconds, except `plot_fig3.m` and `plot_fig4.m`, which compute the analytical predictions and can take a few minutes.

Each plotting script has a variable `q` at the top. `q = 2` (inverse Simpson index) gives the figures of the main text. `q = 0` (richness) and `q = 1` (exponential of Shannon entropy) give the supplementary figures S1–S3, which show simulations only.

## Rerunning the simulations

```matlab
run fig2ABC_without_transmission/simulate_fig2ABC.m
run fig2DEF_with_transmission/simulate_fig2DEF.m
run fig3_number_of_contacts/simulate_fig3.m
run fig4_clusters/simulate_fig4.m
```

Each script overwrites the corresponding file in `results/`. The simulations are long, especially at low immigration, where the burn-in must cover the slow drift of the whole host population. `simulate_fig3.m` and `simulate_fig4.m` print an estimate of the number of events before starting and report their progress when the Parallel Computing Toolbox is available.

Random seeds are fixed (one per simulation job, and one for the generation of the networks), so rerunning a script with the same MATLAB version should reproduce the saved results.

## Parameters

| Symbol in the paper | Variable | Value |
|---|---|---|
| d | `d` | 1 (sets the time unit) |
| b | `b` | 2 |
| N* | `Nstar` | 200 (Figure 2), 100 (Figures 3 and 4) |
| K | `K` | 2 N* |
| S | `S` | 25 |
| H | `H` | 10 (Figure 2), 50 (Figures 3 and 4) |
| θ<sub>c</sub> | `theta_c` | immigration relative to drift, c/d |
| θ<sub>λ</sub> | `theta_l` | transmission relative to drift, λk̄/d |

## Citation

If you use this code, please cite the paper above. *[Citation and Zenodo DOI to be added.]*

## License

MIT License (see `LICENSE`).
