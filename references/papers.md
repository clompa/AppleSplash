# Splash & Float — Literature & Resources

## 1. Core Simulation (Essential)
- **Bender & Koschier (2015)** — [Divergence-Free Smoothed Particle Hydrodynamics](https://animation.rwth-aachen.de/publication/054/) — DFSPH fluid solver.
- **Akinci et al. (2012)** — [Versatile Rigid-Fluid Coupling for Incompressible SPH](https://cgl.ethz.ch/publications/papers/paperSol12.php) — Boundary particles, two-way coupling, thin rigid objects.
- Solenthaler & Pajarola (2009) — [Predictive-Corrective Incompressible SPH](https://doi.org/10.1145/1531326.1531346) — Earlier incompressible SPH method.

## 2. Materials, Adhesion & Coating
- **Akinci et al. (2013)** — [Versatile Surface Tension and Adhesion for SPH Fluids](https://cg.informatik.uni-freiburg.de/publications/2013_SIGGRAPHASIA_surfaceTensionAdhesion.pdf) — Fluid cohesion, wetting, adhesion.
- Härdi et al. (2020) — [Simulating Thin Film Flow Using the Shallow Water Equations and SPH](https://doi.org/10.1016/j.cma.2019.112639) — Thin liquid coatings on curved surfaces.
- Breinlinger et al. (2013) — [Surface Tension and Wetting Effects with SPH](https://doi.org/10.1016/j.jcp.2013.03.004) — Alternative surface-tension and wetting model.

## 3. Neural Simulation / Neural Operators
- **Sanchez-Gonzalez et al. (2020)** — [Learning to Simulate Complex Physics with Graph Networks](https://proceedings.mlr.press/v119/sanchez-gonzalez20a.html) — Particle-based Graph Network Simulator (GNS).
- **Toshev et al. (2024)** — [Neural SPH](https://proceedings.mlr.press/v235/toshev24a.html) — Learned particle dynamics with SPH-based corrections.
- **Wen et al. (2025)** — [Geometry-Aware Operator Transformer (GAOT)](https://camlab-ethz.github.io/GAOT/) — Geometry-aware neural operator using graph representations and transformers.
- Li et al. (2021) — [Fourier Neural Operator](https://arxiv.org/abs/2010.08895) — Grid-based neural operator.
- Li et al. (2023) — [Geometry-Informed Neural Operator (GINO)](https://arxiv.org/abs/2309.00583) — Neural operators for varying 3D geometries.
- Viswanath et al. (2024) — [Reduced-Order Neural Operators](https://arxiv.org/abs/2407.03925) — Lagrangian dynamics on sparse graphs.

## 4. Two-Phase Fluids: Air & Bubbles
- **Lind, Stansby & Rogers (2016)** — [Incompressible–Compressible Flows with a Transient Discontinuous Interface Using SPH](https://doi.org/10.1016/j.jcp.2015.12.005) — Coupled incompressible water and compressible air.
- **Meng et al. (2021)** — [Water Entry Problems Considering Air Effect Using Multiphase Riemann-SPH](https://doi.org/10.1186/s42774-021-00066-x) — Air effects during water entry.
- Fang et al. (2022) — [Multiphase Riemann-SPH for Air-Cushion Effects](https://doi.org/10.1016/j.oceaneng.2022.110789) — Trapped air and impact pressure.

## 5. Fluid Surface Reconstruction & Rendering
- **Yu & Turk (2013)** — [Reconstructing Surfaces of Particle-Based Fluids Using Anisotropic Kernels](https://doi.org/10.1145/2421636.2421641) — Particle-to-mesh reconstruction.
- van der Laan et al. (2009) — [Screen Space Fluid Rendering with Curvature Flow](https://doi.org/10.1145/1507149.1507164) — Real-time rendering alternative.

## 6. Additional Research
- Deng et al. (2026) — [NS-Diff: Fluid Navier-Stokes Guided Video Diffusion](https://openaccess.thecvf.com/content/CVPR2026/html/Deng_NS-Diff_Fluid_Navier-Stokes_Guided_Video_Diffusion_via_Reinforcement_Learning_CVPR_2026_paper.html) — Physics-guided video generation.

## 7. Useful Software & Implementations
- [SPlisHSPlasH](https://github.com/InteractiveComputerGraphics/SPlisHSPlasH) — Reference SPH implementations, DFSPH, coupling, viscosity, adhesion.
- [Splashsurf](https://splashsurf.physics-simulation.org/) — Particle-to-surface reconstruction.
- [Blender](https://www.blender.org/) — Realistic offline fluid rendering.
- [GAOT](https://camlab-ethz.github.io/GAOT/) — Geometry-aware operator transformer implementation.
- [Neural SPH](https://github.com/tumaer/neuralsph) — Learned particle-based fluid dynamics.

The implemented fluid solver and coupling use Bender & Koschier (2015) and
Akinci et al. (2012). The remaining papers provide context for surface effects,
rendering and learned fluid models.
