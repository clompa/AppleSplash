# Splash & Float — Project Manifest

**Project:** Physically-Based Simulation of an Apple Falling into Liquid  
**Context:** ETH Zürich — Physically-Based Simulation in Computer Graphics (Autumn 2026)  
**Team:** Two CSE master's students  
**Status:** Early implementation / evolving design

## 1. Vision

Build a **physically credible, parameterized, visually compelling** simulation of a rigid apple released above a tank of liquid. Its motion after release should emerge from the simulated physics rather than a scripted animation:

**Free fall → impact → splash and waves → submersion → buoyancy → floating or sinking.**

The scene is intentionally simple, but combines free-surface flow, rigid-body dynamics, and two-way fluid–solid interactions. It should support scientific experiments as well as an attractive final rendering.

## 2. Core system

The planned system has three interacting parts:

- **Fluid:** A particle-based incompressible liquid simulation. **DFSPH** is our intended starting point; we will validate the implementation and can revise details if justified.
- **Rigid body:** The apple moves and rotates under gravity and fluid forces, while retaining a fixed shape.
- **Two-way coupling:** The rigid object's surface is sampled with **boundary particles fixed in its local coordinates**. At each timestep, nearby fluid particles interact with those boundary particles. Momentum, forces, and torques must be transferred consistently in both directions. The fluid particles are not converted into boundary particles.

The primary scene is an apple entering water. Important controllable parameters include drop height, horizontal entry position, initial object state, apple size/mass/density, and liquid properties such as density and viscosity.

We want the simulation and rendering pipelines to be conceptually separate: physical state first, surface reconstruction and visualization afterward.

## 3. Targets and scope

### Minimum — defensible fallback

- A stable **2D** incompressible liquid simulation.
- A simple rigid circle entering the fluid and interacting with it.
- Observable waves, impact response, and buoyancy/floating behavior.
- Repeatable test scenes and basic validation.

### Desired — primary deliverable

- **3D DFSPH** liquid simulation with two-way coupling to a rigid apple-shaped object.
- Credible impact, splashing, submersion, and subsequent floating/sinking behavior.
- Adjustable initial conditions and material parameters for controlled comparisons.
- Clear diagnostics, quantitative validation, and smooth, attractive rendering.

### Optional extensions — independent, not prerequisites

1. **Splash & Coat:** Different liquids (including honey-like viscous liquids); surface tension and fluid–solid adhesion; wetting, coating, and dripping. Consider a thin-film model only if a particle representation cannot resolve the coating adequately.
2. **Learned fluid surrogate:** Generate trajectories with the classical solver, then investigate a particle/graph-based learned fluid model (e.g., GNN, potentially geometry-aware neural operators such as GAOT). Prefer retaining classical rigid-body integration. Evaluate prediction accuracy, multi-step stability, generalization, and actual computational speedup. Generalization to unseen rigid shapes is a question to test, **not an assumed capability**.
3. **Thin rigid objects:** Test single-layer boundary-particle representations (e.g., slices or plates).
4. **Air / bubbles — stretch goal:** Explore simplified entrained-bubble dynamics or, more ambitiously, a true two-phase air–water simulation. These are distinct levels of physical fidelity; full two-phase simulation is not part of the core deliverable.

Do not let optional features jeopardize a working classical baseline.

## 4. Scientific and engineering priorities

1. **Correctness before appearance:** Numerics and physical behavior must work independently of rendering.
2. **Incremental complexity:** Prefer controlled tests, then 2D coupling, then 3D, then material or learning extensions.
3. **Two-way physical consistency:** The water responds to the apple, and the apple responds to the water. Avoid scripted impact/floating trajectories in the core simulation.
4. **Explainable implementation:** We must be able to derive, understand, and defend the numerical methods and their approximations, including code produced by agents.
5. **Reproducibility:** Store scene parameters, solver settings, meaningful outputs, and diagnostics so experiments can be repeated.
6. **Modularity:** Keep fluid dynamics, rigid bodies, coupling, scene configuration, diagnostics, and rendering conceptually separate. Do not prematurely enforce a folder structure or framework.

Useful validation questions include: Is liquid mass conserved? Does the solver remain stable with timestep/resolution changes? Does free fall agree with analytical motion before impact? Does equilibrium submersion agree with Archimedes' principle for simple shapes? Are transferred forces/impulses physically consistent? What changes with drop height, density, and viscosity?

## 5. Workflow with coding agents

Agentic coding is central to development, **but agent output is not automatically trusted**.

- Before a substantial implementation decision, explain the design alternatives and numerical tradeoffs. Do not silently commit the project to a language, engine, dependency, discretization, or GPU framework.
- Add focused tests or reproducible experiments alongside new simulation components.
- Make physical assumptions and known approximations explicit; do not present visual plausibility as proof of correctness.
- Prefer understandable, maintainable code over clever but opaque optimizations.
- Distinguish implemented, experimentally validated, planned, and speculative features in all documentation.

## 6. References guiding the approach

- **Bender & Koschier (2015)** — *Divergence-Free Smoothed Particle Hydrodynamics* (DFSPH fluid solver).
- **Akinci et al. (2012)** — *Versatile Rigid-Fluid Coupling for Incompressible SPH* (boundary particles and rigid–fluid exchange).
- **Akinci et al. (2013)** — *Versatile Surface Tension and Adhesion for SPH Fluids* (optional coating extension).
- **Sanchez-Gonzalez et al. (2020)** — *Learning to Simulate Complex Physics with Graph Networks* (optional learned particle dynamics).
- **Toshev et al. (2024)** — *Neural SPH* (optional learned simulator with physical corrections).

These are **design references**, not a requirement to copy any one implementation verbatim. The combination of methods and their numerical consistency must be verified.


