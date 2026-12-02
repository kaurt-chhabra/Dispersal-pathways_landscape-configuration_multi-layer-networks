# Dispersal-pathways_landscape-configuration_multi-layer-networks
This repository contains codes to generate data and figures for the manuscript entitled "Dispersal pathways and landscape configuration shape critical transitions in multi-layer ecological networks"

The code uses these tools

- MATLAB (tested with R2025b)
- Optimization Toolbox (`fsolve`)
- Parallel Computing Toolbox 

## Files/ codes description

The file `main.m` runs the simulation that sets up the model and calls other files. In the file `main.m` there are two user options:

- `'figures'` (default): plots Figs. 2-5 from the results stored in `data/`
- `'full'`: repeats all simulations, overwrites the files in `data/` and then plots the figures


The file `common.mat` holds the parameters (`par`), the replicate networks (`nets`) and the perturbed patches (`pert`), and it is used by all the other scripts.

For Fig. 2, `fig2_data.mat` (generated from `run2.m`) stores the mean biomass after degradation (`Xdeg`) and after restoration (`Xres`) for each combination of ε, *D* and *W*, in that order.

For Fig. 3, `fig3_data.mat` (generated from `run3.m`) stores the collapse threshold (`Wcol`), the recovery threshold (`Wrec`) and the hysteresis area (`Hyst`). Their dimensions are replicate, topology, ε and *D*. The response curves `Xdeg` and `Xres` are saved in the same file and have *W* as a fifth dimension.

For Fig. 4, `fig4_data.mat` (generated from `run4.m`) stores the degradation vulnerability (`Vdeg`) and the restoration effectiveness (`Eres`), again ordered as replicate, topology, ε and *D*.

For Fig. 5, `fig5_data.mat` (generated from `run5.m`) stores the sensitivity ratio (`chi`), the variation of biomass across patches (`CV`) and the linear resilience (`Rlin`), all ordered as replicate, topology, ε and *D*. The mode-mixing fraction (`ThetaOff`) depends only on replicate and topology.

Wherever topology is a dimension, the order is grid, random, scale-free.

The grid values (`W`, `epsv`, `Dv`, `epsMap`, `DMap`, `epsCurve`, `DCurve`) are stored in the same files. `NaN` marks cases where a quantity is not defined, for example where no vegetated state exists.

Networks and perturbed patches are generated from fixed random seeds (`par.seed`), so every run uses the same ones.

The code for the supplementary figures (Figs. S1.1-S1.7) is in the folder `supplementary/`; see the `README.md` in that folder.

## Licence

Code: MIT licence (see `LICENSE`). Data (files in `data/`): CC BY 4.0.
