# Supplementary figures

Code and data for Figs. S1.1-S1.7. The parameters and networks are those of the main text (`../data/common.mat`), and the shared functions are in `../functions`.

## Files

`mainS.m` sets the supplementary parameters and plots the figures. It has two options:

- `'figures'` (default): plots Figs. S1.1-S1.7 from the stored results
- `'full'`: repeats the supplementary simulations, overwrites the files in `data/` and then plots the figures

| Figure | Simulation | Plot | Data |
|---|---|---|---|
| S1.1 | `runS1.m` | `figS1.m` | `data/figS1_data.mat` |
| S1.2 | main text (`run3.m`, `run5.m`) | `figS2.m` | `../data/fig3_data.mat`, `../data/fig5_data.mat` |
| S1.3 | main text (`run3.m`) | `figS3.m` | `../data/fig3_data.mat` |
| S1.4 | `runS4.m` | `figS4.m` | `data/figS4_data.mat` |
| S1.5 | `runS5.m` | `figS5.m` | `data/figS5_data.mat` |
| S1.6 | `runS6.m` | `figS6.m` | `data/figS6_data.mat` |
| S1.7 | `runS7.m` | `figS7.m` | `data/figS7_data.mat` |

`data/commonS.mat` holds the supplementary parameters (`sup`).

## Data

Topology is ordered grid, random, scale-free, except in Fig. S1.7 (scale-free, grid).

- `figS1_data.mat`: linear resilience of the collapsed state (`Rlin`; replicate, topology, ε, *D*) at stress `W`.
- `figS4_data.mat`: mean biomass without perturbation (`Xu`), after degradation (`Xdeg`) and after restoration (`Xres`), ordered as replicate, topology, ε, *D*, *W*. `xh` is the vegetated biomass of an isolated patch at each *W*.
- `figS5_data.mat`: collapse (`Wcol`) and recovery (`Wrec`) thresholds, ordered as replicate, topology, perturbed fraction `p`, *D*, at ε = `eps1`.
- `figS6_data.mat`: mode-mixing fraction (`ThetaOff`; replicate, topology, mean degree `kappa`).
- `figS7_data.mat`: mode-mixing fraction of the inter-layer networks (`ThetaObs`; replicate, topology) and of the rewired networks (`ThetaNull`; replicate, rewiring, topology).
