# CO2 and Black Carbon Mitigation Models

MATLAB code for reproducing figures in two papers on CO2 concentration dynamics and mitigation tradeoffs:

1. **Seshadri, A.K. (2015).** Economic tradeoffs in mitigation, due to different atmospheric lifetimes of CO2 and black carbon. *Ecological Economics*, 114, 47–57. [doi:10.1016/j.ecolecon.2015.03.010](https://doi.org/10.1016/j.ecolecon.2015.03.010)

2. **Seshadri, A.K. (2016).** Decarbonization rate and the timing and magnitude of the CO2 concentration peak. *Global and Planetary Change*, 146, 22–29. [doi:10.1016/j.gloplacha.2016.09.005](https://doi.org/10.1016/j.gloplacha.2016.09.005)

## Repository Structure

```
CO2_mitigation_models/
├── Paper1_Ecological_Economics/         # Seshadri (2015), Ecol Econ 114, 47-57
│   ├── Fig0_historicalrun.m             # Historical validation
│   ├── Fig1.m                           # Fig 1: peak concentration vs mitigation timescale
│   ├── Figs2_3.m                        # Figs 2-3: concentration trajectories and costs
│   ├── Figs4_5.m                        # Figs 4-5: parameter sensitivity
│   ├── Fig6.m                           # Fig 6: BC forcing effects
│   ├── bcconc.m                         # Black carbon concentration ODE
│   ├── calcx.m                          # Analytical single-box solution
│   ├── co2conc.m                        # CO2 concentration via impulse response
│   ├── twoboxmodel2f.m                  # Two-box energy balance model
│   ├── twoboxmodel2f_hist.m             # Two-box model (historical forcing only)
│   ├── co2.txt                          # Historical CO2 emissions
│   ├── histF.txt                        # Historical radiative forcing
│   └── RFother.txt                      # RCP radiative forcing scenarios
│
└── Paper2_Global_Planetary_Change/      # Seshadri (2016), G&PC 146, 22-29
    ├── Fig1_2_3_4_5.m                   # Figs 1-6: time-delay analysis
    ├── Fig6.m                           # Fig 6: sensitivity to CO2 cycle parameters
    ├── co2conc_co2only.m                # CO2 concentration with parameterized emissions
    ├── getnpointavg.m                   # Running mean utility
    └── co2.txt                          # Historical CO2 emissions
```

## Usage

Each paper directory is self-contained. Navigate to the directory and run the figure scripts:

```matlab
% Paper 1
cd Paper1_Ecological_Economics
Fig1           % Figure 1
Figs2_3        % Figures 2 and 3
Figs4_5        % Figures 4 and 5
Fig6           % Figure 6

% Paper 2
cd ../Paper2_Global_Planetary_Change
Fig1_2_3_4_5   % Figures 1-6
Fig6           % Figure 6 (sensitivity analysis)
```

## Requirements

- MATLAB (tested with R2014b+)
- No additional toolboxes required

## Models

**Paper 1** uses a two-box energy balance model driven by CO2 and black carbon concentrations under different mitigation scenarios, computing temperature response and economic cost tradeoffs.

**Paper 2** derives and verifies analytical approximations for the time-delay between peak CO2 emissions and peak CO2 concentrations, as a function of decarbonization rate and CO2 cycle parameters.

Both papers use a 4-component impulse response function for the carbon cycle to compute CO2 concentrations from emissions.

## Citation

```bibtex
@article{Seshadri2015,
  title   = {Economic tradeoffs in mitigation, due to different atmospheric
             lifetimes of {CO2} and black carbon},
  author  = {Seshadri, Ashwin K.},
  journal = {Ecological Economics},
  volume  = {114},
  pages   = {47--57},
  year    = {2015},
  doi     = {10.1016/j.ecolecon.2015.03.010}
}

@article{Seshadri2016,
  title   = {Decarbonization rate and the timing and magnitude of the
             {CO2} concentration peak},
  author  = {Seshadri, Ashwin K.},
  journal = {Global and Planetary Change},
  volume  = {146},
  pages   = {22--29},
  year    = {2016},
  doi     = {10.1016/j.gloplacha.2016.09.005}
}
```

## License

MIT License — see [LICENSE](LICENSE).

## Contact

**Ashwin K. Seshadri** — Indian Institute of Science, Bengaluru — ashwins@iisc.ac.in
