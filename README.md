# allee-dispersal
Code supporting "Asymmetric dispersal alters extinction dynamics in a two-patch metapopulation under an Allee effect".

## R_scripts
All figure creation code is included in "R_scripts" folder. 
- _utilities.R_ holds functions updating Matlab and Mathematica code to R for 2026 submission.
- _createFigures.R_ holds functions to create figures 1-4 from 2026 submission.

## figures
Holds all figures (1-4) from 2026 submission, in .eps, .pdf, and .png format.

## legacy_files
Original code written from 2015-2017 is included in "legacy_files" folder. 

### mathematica files
- _changes.nb_ tests parameter changes to observe perturbation of parameters.
- _epsilon.nb_ Analysis of critical theta values (fig. 1).
- _perturbation.nb_ Local stability adn perturbation analysis around equilibria.

### matlab functions
- _ineq.m_ helper function for inequality conditions in proofs
- _inequalities.m_ parameter-space exploration of analytical conditions.
- _lyapunov.m_ computes Lyapunov function described in the manuscript
- _odefun.m_ core ODE system for the paper.
- _oyster_sim.m_ simulates population trajectories and time series (simulateTrajectory() in R code)
- _pplane8.m_ https://github.com/ChingyCheng/pplane8/blob/main/pplane8.m
