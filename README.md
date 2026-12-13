# XCI Model 

### Main Directories

- **`Fig1/`** - Code for generating Figure 1 (activator inhibition model)
- **`Fig2/`** - Code for generating Figure 2 (SPEN depletion model and comparison with activator inhibition model)
- **`Fig3/`** - Code for generating Figure 3 (Tetraploid cell XCI model)
- **`Fig4/`** - Code for generating Figure 4 (Model with transient peak of Xist)
- **`Fig5/`** - Code for generating Figure 5 (Particle-based simulations)
- **`Supplemental figures/`** - Code for all supplemental figures
- **`EA_for_activator_inhibition_model/`** - Evolutionary algorithm for parameter optimization (activator inhibition model)
- **`EA_for_SPEN_depletion_model/`** - Evolutionary algorithm for parameter optimization (SPEN depletion model)
- **`Smoldyn_simulations_for_Fig5/`** - Particle-based simulations using Smoldyn

### Key Files

- **`Parameters_for_activator_inhibition.csv`** - Optimized parameters for the activator inhibition model
- **`Parameters_for_SPEN_depletion.csv`** - Optimized parameters for the SPEN depletion model

## Requirements

### Software Dependencies

- **Python 3.x** with packages:
  - `numpy`
  - `scipy`
  - `matplotlib`
  - `pandas`
  - `seaborn`
  - `deap` (Distributed Evolutionary Algorithms)
  - `jupyter`

- **MATLAB** (for .m files)
  - Required for ODE integration and figure generation

- **Smoldyn** (for spatial simulations)
  - Stochastic spatial simulation software
  - Required for Figure 5

## Citation

Please cite the associated publication when using this code.
