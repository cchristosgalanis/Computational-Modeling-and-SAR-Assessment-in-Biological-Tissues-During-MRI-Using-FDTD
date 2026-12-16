# Computational Modeling and SAR Assessment in Biological Tissues During MRI Using FDTD

A computational electromagnetics project developed for the
**Electromagnetic Compatibility (EMC)** course at the University of
Western Macedonia.

The project implements simplified **Finite-Difference Time-Domain
(FDTD)** solvers in **C++** to study electromagnetic field propagation
and estimate the **Specific Absorption Rate (SAR)** in biological tissue
during Magnetic Resonance Imaging (MRI). Python is used for processing
and visualizing simulation results.

## Overview

MRI systems use radio-frequency (RF) fields to excite nuclear spins.
These fields also induce electric fields and currents in biological
tissue, which can lead to energy absorption and tissue heating. SAR
quantifies the absorbed RF power per unit mass.

This project investigates that interaction through progressively more
detailed numerical models:

1.  **1D propagation in free space** --- implementation of the Yee
    staggered grid and time-stepping scheme, with a sinc-modulated RF
    excitation pulse.
2.  **1D lossy biological medium** --- introduction of tissue
    permittivity and electrical conductivity, absorbing boundary
    conditions (PML), and time-averaged SAR estimation.
3.  **2D TMz tissue model** --- simulation of a transverse tissue
    cross-section, an idealized birdcage RF coil, and a concentric
    multilayer phantom consisting of muscle, fat, and skin.

The models focus on a representative **1.5 T MRI system**, with a Larmor
frequency of approximately **63.87 MHz**.

## Main Features

-   C++ implementation of 1D and 2D FDTD solvers.
-   Yee staggered spatial and temporal discretization.
-   Sinc-modulated RF excitation.
-   Modeling of lossy dielectric biological media.
-   Perfectly Matched Layer (PML) absorbing boundaries.
-   Time-averaged SAR calculation.
-   Idealized 32-rung birdcage coil with quadrature excitation.
-   Concentric multilayer tissue phantom (muscle, fat, and skin).
-   Python-based processing and visualization of simulation data.
-   Numerical verification against analytical solutions.

## Numerical Models

### 1D model

The one-dimensional model first examines electromagnetic wave
propagation in free space. It is then extended to a lossy dielectric
medium using representative biological tissue parameters.

For the 1.5 T reference case, the homogeneous tissue verification uses:

  Parameter                           Value
  ---------------------------- ------------
  Larmor frequency                63.87 MHz
  Relative permittivity, εr           76.87
  Electrical conductivity, σ       0.48 S/m
  Mass density, ρ                1040 kg/m³

The FDTD implementation is verified against the analytical attenuation
and propagation characteristics of a homogeneous lossy medium.

### 2D model

The two-dimensional model uses the TMz formulation and represents an
idealized birdcage coil around a circular, multilayer tissue phantom.

**Coil model** - 32 equally spaced conductor rungs. - Coil radius: 0.32
m. - Quadrature-phase current excitation. - Sinc pulse envelope with a
Hanning window.

**Tissue phantom** - Muscle: inner circular region, radius 0.15 m. -
Fat: surrounding layer, 0.04 m thick. - Skin: outer layer, 0.005 m
thick.

The 2D simulation described in the accompanying project report uses a
0.8 m × 0.8 m computational domain, a 700 × 700 grid, and a total
simulation time of 400 ns.

## Verification and Reported Results

The solvers are checked against analytical solutions before being used
for the tissue phantom simulations.

### 1D verification

For the homogeneous lossy tissue case, the report gives the following
comparison between analytical and FDTD results:

  Quantity                    Analytical          FDTD
  ------------------------ ------------- -------------
  Attenuation constant α     8.3895 Np/m   8.3896 Np/m
  Penetration depth           11.9196 cm    11.9195 cm
  Wavelength in tissue        43.5531 cm    43.5525 cm
  Normalized RMSE                    ---   2.57 × 10⁻⁶

### 2D verification

The 2D solver is compared with the analytical Bessel-function solution
for a homogeneous circular tissue phantom. The reported average
coefficient of determination is:

-   **R² = 0.99995** for the electric-field magnitude.
-   **R² = 0.999999** for SAR.
-   Maximum reported directional amplitude-isotropy deviation:
    **0.064%**.

The residual field at the outer PML boundary is reported to remain below
**0.0061%** of the maximum tissue-field value in this verification case.

### Multilayer phantom SAR

For the 2D multilayer phantom, the report applies a 10 g spatial
averaging procedure over active tissue cells and a representative
clinical duty cycle of 2.5%.

  -----------------------------------------------------------------------
  Quantity                  Maximum                RMS               Mean
  -------------- ------------------ ------------------ ------------------
  Raw SAR during         45.28 W/kg         15.26 W/kg         11.49 W/kg
  the pulse                                            

  Clinical SAR           0.634 W/kg         0.328 W/kg         0.280 W/kg
  (10 g, 2.5%                                          
  duty cycle)                                          
  -----------------------------------------------------------------------

The report compares the clinical SAR values with the normal-operation
limits stated for IEC 60601-2-33: **10 W/kg local** and **2 W/kg
whole-body**. These are the values used in the report's comparison; the
simulation should not be interpreted as a complete clinical safety
assessment.

## Technologies

-   **C++** --- implementation of the FDTD solvers.
-   **Python** --- processing and visualization of simulation results.

No commercial electromagnetic simulation software or ready-made FDTD
library was used for the solver implementation, according to the project
report.

## Repository Contents

The accompanying technical report describes the methodology,
mathematical formulation, verification procedures, and simulation
results.

> The exact source-file layout, executable names, and build commands
> depend on the files included in this repository. Add project-specific
> compilation and execution instructions here once the C++ and Python
> source files are organized in the repository.

## Scope and Limitations

This is an academic computational modeling project. The models are
intentionally simplified and should be interpreted within their stated
assumptions.

In particular:

-   The 1D tissue model uses simplified homogeneous-medium assumptions.
-   The 2D birdcage coil is idealized: the model uses conductor rungs
    and prescribed phase-shifted currents, while omitting details such
    as end rings, tuning capacitors, and RF shielding.
-   The phantom uses simplified concentric tissue layers.
-   The 2D formulation is a TMz cross-sectional model, not a full
    three-dimensional human-body simulation.
-   The reported SAR comparison does not establish clinical
    certification or validate a medical device.

The results are intended for academic study of FDTD methods, RF field
interactions, and computational SAR estimation.

## References

The theoretical background and modeling approach are based on the
references listed in the project report, including:

1.  R. W. Brown et al., *Magnetic Resonance Imaging: Physical Principles
    and Sequence Design*, 2nd ed., Wiley-Blackwell, 2014.
2.  T. M. Fiedler, M. E. Ladd, and A. K. Bitz, "SAR simulations &
    safety," *NeuroImage*, vol. 168, pp. 33--58, 2018.
    https://doi.org/10.1016/j.neuroimage.2017.03.035
3.  C. Gabriel, S. Gabriel, and E. Corthout, "The dielectric properties
    of biological tissues: I. Literature survey," *Physics in Medicine
    and Biology*, vol. 41, no. 11, pp. 2231--2249, 1996.
4.  K. S. Yee, "Numerical solution of initial boundary value problems
    involving Maxwell's equations in isotropic media," *IEEE
    Transactions on Antennas and Propagation*, vol. 14, no. 3,
    pp. 302--307, 1966.
5.  IEC 60601-2-33:2022, *Medical electrical equipment -- Part 2-33:
    Particular requirements for the basic safety and essential
    performance of magnetic resonance equipment for medical diagnosis*,
    2022.

For the complete bibliography and detailed derivations, consult the
project report.

## Academic Context

**Course:** Electromagnetic Compatibility (EMC)\
**Institution:** University of Western Macedonia --- School of
Engineering\
**Department:** Electrical and Computer Engineering\
**Project year:** 2026
