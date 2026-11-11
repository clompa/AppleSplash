# Numerical method

The implementation independently follows Bender & Koschier (2015), especially
Algorithms 1–3 and the static-boundary modification to Eq. 8:
https://animation.rwth-aachen.de/media/papers/2015-SCA-DFSPH.pdf

It uses their density-before-advection, divergence-after-advection ordering.
It does not use pressure warm starting or velocity smoothing. A configurable
Jacobi relaxation of 0.5 is applied to incremental corrections.

## 2D cubic spline

With support radius R, h=R/2, q=|r|/h:

    W(r) = 10 / (7 pi h²) * f(q)
    f(q) = 1 - 1.5 q² + 0.75 q³           for 0 <= q < 1
           0.25 (2-q)³                   for 1 <= q < 2
           0                             otherwise

The gradient is the derivative of the same kernel, with a zero self-gradient.
The density sum includes self; gradient neighborhoods exclude self. A uniform
grid of cell width R supplies candidates from nine cells, followed by an exact
radial support test. Particle order and neighbor traversal are deterministic.

## Rest-area form of DFSPH

All fluid particles have the same rest area A=spacing² and mass rho0*A*depth.
Wall samples have area B=spacing² and zero velocity. Define:

    s_i = rho_i/rho0 = sum_fluid A W_ij + sum_boundary B W_ib
    g_ij = A grad W_ij
    G_i  = sum_fluid g_ij + sum_boundary B grad W_ib
    d_i  = (D rho_i / Dt)/rho0
         = v_i dot G_i - sum_fluid v_j dot g_ij
    divergence_i = -d_i/s_i

The equal-mass fluid projection diagonal is:

    D_i = |G_i|² + sum_fluid |g_ij|²

Stationary boundaries contribute to G_i, but not the second sum: their velocities
cannot change in response to pressure. This is important at corners and walls.
A diagonal at or below 1e-12/spacing² is treated as singular, with zero inverse.
Such a particle's residual is still counted and can cause nonconvergence.

For density correction, use the linearized prediction:

    e_i = max(s_i + dt*d_i - 1, 0)

For divergence correction, use:

    e_i = max(dt*d_i, 0)

For divergence only, particles with fewer than the configured minimum number of
fluid neighbors receive zero correction coefficients and are excluded from the
stopping average. Corrections from eligible neighbors may still affect them.
Their actual divergence is never censored in output. No 3D neighbor threshold is
assumed.

At each Jacobi iteration:

    c_i = relaxation * e_i / (dt * D_i)
    delta_v_i = -c_i*G_i - sum_fluid c_j*g_ij

All e_i and c_i are computed before velocities change. Neighborhoods and geometry
remain fixed during each projection. Equal fluid masses and antisymmetric kernel
gradients make the fluid-fluid correction conserve linear momentum; walls exert
external impulses. A projection stops after its minimum iterations when the mean
positive residual is below tolerance, or at the maximum iteration count. Both
mean and maximum final residual are stored, and a cap that misses tolerance is
reported as a failure.

After the density solve, x += dt*v. Recompute neighborhoods, densities, and D_i,
then project the divergence. The actual new density can differ from its linear
prediction; this difference is a reason to record both and compare timesteps.
A gravitational predictor followed by this position update is first-order
semi-implicit integration, not an energy-conserving integrator.

## Walls

The regular tank wall volume is filled with samples over a thickness of at least
R. They supply missing SPH support. Using surface-normalized Akinci volumes on
this thick regular lattice caused about 13% initial excess density in the first
test; the implementation therefore uses ordinary area quadrature here. The
initial-wall-density regression protects against that startup artifact. This
choice is a simplification for a rectangular tank, not the later rigid-apple
coupling model.

Boundary density alone cannot enforce nonpenetration at an under-dense free
surface. Each residual evaluation therefore also applies a geometric, frictionless
normal-velocity constraint. Before advection it restricts velocities whose swept
segment crosses a finite wall. At a current contact, the post-advection projection
removes velocity into the wall. Two passes handle corners, and a per-wall side
label handles roundoff at contact and permits legitimate motion outside the open
tank. There is no post-integration position correction.

This split contact/projection treatment is an explicit approximation. Both the
pressure projection and contact can remove mechanical energy. Contact impulses
and kinetic-energy changes are recorded, but this does not establish a rigorous
discrete energy budget or prove convergence of the combined constraints.

## Diagnostics

    K = sum_i 0.5*m*|v_i|²
    U = -sum_i m*gravity dot (x_i - tank.min)
    E = K + U

Density errors are relative to rho0; positive compression and signed/absolute
errors are distinct. Raw divergence uses the continuity estimate above in 1/s;
positive density-rate residuals describe compression only. The divergence stopping
residual is dimensionless and depends on dt. “Bulk” means s_i >= the configured
support threshold and is only a sampling-support heuristic.

Mass is fixed by construction. Fluid momentum changes under gravity and static
walls, so fluid momentum conservation is only tested in isolated pair interactions.
No pressure field in pascals is reconstructed from the two correction solves.

Per-stage contact energy is now recorded separately, so density_contact_delta_ke
plus divergence_contact_delta_ke equals contact_delta_ke. Subtract the matching
contact column from each projection column to obtain its pressure-only change.
See [energy_investigation.md](energy_investigation.md) for the independent numerical
Jacobian audit and the measured energy-loss sensitivity study.
