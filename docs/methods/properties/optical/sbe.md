# Real-time Semiconductor Bloch Equations

A real-time propagation methods can also be applied to periodic materials, where the propagation of
the density matrix is done via semiconductor Bloch equations
\[[Wilhelm2021](https://doi.org/10.1103/PhysRevB.103.125419)\]. In CP2K, the implementation of SBEs
propagates the one-particle density matrix resolved in the atomic bands basis

$$ |\mu \vec{k}> = \sum _ {\vec R} \mathrm{e}^{i \vec{k} \cdot \vec{R}} |\mu \vec{R}> ,
$$

where $\mu$ is the atomic basis index, $\vec{R}$ is the lattice vector of an image cell and
$\vec{k}$ is the wavevector of the atomic band state.

The movement of electrons in the material is excited by coupling to electric field, which is done
through the vector potential, i.e. within the velocity gauge of the dipole approximation.
Furthermore, the static basis is transformed into a co-moving one
\[[Thümmler2026](https://doi.org/10.1016/j.cpc.2025.109958)\], leading to decoupling of the separate
$\vec{k}$ samples of the density matrix. Then, the equation of motion becomes the following matrix
equation (in atomic units).

$$
\frac{\partial}{\partial t} (\rho (\vec{k}, t))_{\mu \nu} = -\mathrm{i} \left (
    S^{-1} (\vec{k}_t) (H(\vec{k}_t, t) + \vec{E}(t) \cdot \vec{d}^\dagger (\vec{k}_t)) \rho(\vec{k}, t) \right . \\
    \left . -
    \rho(\vec{k}, t) (H(\vec{k}_t, t) + \vec{E}(t) \cdot \vec{d} (\vec{k}_t) ) S^{-1} (\vec{k}_t)
    \right ) _ {\mu \nu}
$$

where $\mu,\nu$ are atomic basis indices, $\vec{k}_t = \vec{k} + \vec{A}(t)$ is the shifted
wavevector due to vector potential

$$
\vec{A}(t) = - \int ^ t \mathrm{d}t' \vec{E} (t') ,
$$

where $\vec{E}(t)$ is the time-dependent electric field, $S^{-1}(\vec{k}_t)$ is the inverse overlap
matrix at wavevector $\vec{k}_t$, $H(\vec{k}_t,t)$ is the Hamiltonian, which is here taken in an
approximation as the equilibrium Hamiltonian

$$
H(\vec{k}_t, t) = H^0 (\vec{k}_t) ,
$$

derived from the DFT SCF bands and band energies and $d(\vec{k}_t)$ is the atomic dipole matrix,
which is in general not Hermitian with

$$
d^*_{\nu \mu} (\vec{k}) = d_{\mu \nu} + \mathrm{i} \frac{\partial S_{\mu \nu}}{\partial \vec{k}}
$$

The SCF Hamiltonian satisfies $H^0_{\nu\mu}(-\vec{R}) = H^0_{\mu\nu}(\vec{R})$ only to its numerical
accuracy, so before the propagation each image cell $\vec{R}$ gets
$\tfrac{1}{2}[H^0_{\mu\nu}(\vec{R}) + H^0_{\nu\mu}(-\vec{R})]$. Then $H^0(\vec{k})$ and its
derivative $\partial H^0/\partial \vec{k}$, which enters the current, are Hermitian, and the current
has no imaginary part beyond rounding. The output reports the largest
$|H^0_{\nu\mu}(-\vec{R}) - H^0_{\mu\nu}(\vec{R})|$ before symmetrising and warns when it exceeds
$10^{-6}$ times the largest $|H^0_{\mu\nu}(\vec{R})|$. A difference that large in an $H^0$ read from
the [RESTART_HAM](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.PRINT.RESTART_HAM) file can mean
that its images belong to other cells, which the file's check of cell and atoms does not cover;
removing the file makes SBE run the SCF again.

The interactions are included only on a simple phenomenological level via band
[dephasing time](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.STRONG_FIELD_PROPAGATION_IN_SOLIDS.DEPHASING_TIME)
$T_2$, which adds a term in band basis

$$
\frac{\partial \rho_\mathrm{deph} (\vec{k}, t)}{\partial t}_{m n} =
-\frac{1-\mathrm{e}^{-(\epsilon_m (\vec{k}_t) - \epsilon_n(\vec{k}_t))^2/w^2}}{T_2} \rho_{m n} (\vec{k}, t)
$$

where $m,n$ are band indices, $\epsilon_{m/n}(\vec{k}_t)$ are band energies and $w$ is the
[energy window without dephasing](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.STRONG_FIELD_PROPAGATION_IN_SOLIDS.ENERGY_WINDOW_WITHOUT_DEPHASING).
The default parameters are $T_2 = 1000 \: \mathrm{fs}$ and $w=25 \: \mathrm{meV}$. For $T_2=0$, the
dephasing is switched off.

The energy window $w$ ensures that diagonal elements and elements from degenerate bands do not get
damped -- otherwise, the number of electrons in the system might decrease. Note also that the
inclusion of the dephasing time breaks the idempotency of the density matrix. The choice here should
be such that numerically non-degenerate bands which are however physically degenerate (for example
at band crossings) have numerical energy difference well below $w$, while energetically distinct
bands have differences well above $w$.

The propagation is implemented at the RK4 level. The
[KPOINT](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.STRONG_FIELD_PROPAGATION_IN_SOLIDS.KPOINTS)
at which the density matrix is sampled are setup independently of the grid used in the SCF.
Currently, Monkhorst-Pack grids are available (via
[GRID](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.STRONG_FIELD_PROPAGATION_IN_SOLIDS.KPOINTS.GRID))
as well as high-symmetry lines definable via
[KPOINT_SET](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.STRONG_FIELD_PROPAGATION_IN_SOLIDS.KPOINTS.KPOINT_SET)
or general listing of kpoints via general
[KPOINTS](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.STRONG_FIELD_PROPAGATION_IN_SOLIDS.KPOINTS.KPOINT).

When all [EFIELD](#CP2K_INPUT.FORCE_EVAL.DFT.EFIELD) sections point along one direction $\hat{p}$
(or its opposite), the vector potential stays on that line, $\vec{A}(t) = a(t)\,\hat{p}$ with
$a(t) = \hat{p}\cdot\vec{A}(t)$, and the phase $\mathrm{e}^{\mathrm{i}\vec{A}\cdot\vec{R}}$ of an
image cell depends only on its position $\hat{p}\cdot\vec{R}$ along the field. The same holds
without an EFIELD section, where $\vec{A} = 0$. The image cells are then grouped by that position,
and the sum over each group is stored once per $\vec{k}$ point, so that the matrices at $\vec{k}_t$
need one term per group instead of one per image cell. Summing over the groups is faster than
summing over the image cells and changes the results only by rounding. The output reports the number
of groups, or why they are not used: EFIELD sections whose
[POLARISATION](#CP2K_INPUT.FORCE_EVAL.DFT.EFIELD.POLARISATION) points in several directions, one of
amplitude zero included; too few image cells per group; or more stored sums per MPI rank than the
cap the output names.

With one spin, the overlap matrix, its inverse, the dipole matrices, $H^0$ and its bands and band
energies at the end of a time step are kept for each $\vec{k}$ point, since the first stage of the
next step needs them at the same $\vec{A}$; only the sum of $H^0(\vec{k}_t)$ and
$\vec{E}(t)\cdot\vec{d}(\vec{k}_t)$ is formed again there. Keeping them saves one of the five
evaluations of these matrices per step (four RK4 stages and one at the end of the step) and leaves
the results unchanged. The output reports the number of $\vec{k}$ points kept, or why none are: two
spins, or more kept matrices per MPI rank than the cap the output names.

The output of the propagation is now done via time-dependent observables, namely

- the time-dependent band occupations
  [OCCUPATIONS_MO](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.PRINT.OCCUPATIONS_MO)
  - these can also be printed per-kpoint via
    [OCCUPATIONS_KP](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.PRINT.OCCUPATIONS_KP)
- the time-dependent integrated (polarisation) current per unit cell
  [CURRENT_INT](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.PRINT.CURRENT_INT)
- the current per unit cell of $\rho(\vec{k},t) - P^0(\vec{k}_t)$, defined below,
  [CURRENT_INT_INDUCED](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.PRINT.CURRENT_INT_INDUCED)

On a finite $\vec{k}$-grid,
[CURRENT_INT](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.PRINT.CURRENT_INT) also contains the
current of the bands filled in the initial state, carried rigidly to $\vec{k}_t$. A filled band
carries no current in the $\vec{k}$-continuum, but its current summed over a finite grid does not
vanish.
[CURRENT_INT_INDUCED](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.PRINT.CURRENT_INT_INDUCED)
prints the current of $\rho(\vec{k}, t) - P^0(\vec{k}_t)$ instead, where $P^0 = C f C^\dagger$ is
built from the eigenvectors $C$ of $H^0(\vec{k}_t)$ and the occupations $f$ of the initial state.
Both currents agree in the $\vec{k}$-continuum. CURRENT_INT_INDUCED has the smaller grid error when
$\rho(\vec{k}, t)$ stays close to $P^0(\vec{k}_t)$, i.e. when the electrons remain in the filled
bands of the shifted $\vec{k}$-point, as in a material whose gap is large compared with the photon
energy. Near a band crossing at the Fermi level, as at a Dirac point, electrons whose momentum
passes the crossing end up in the empty band and $\rho(\vec{k}, t)$ departs from $P^0(\vec{k}_t)$;
once the grid resolves the region of $\vec{k}$ that the field drives across the crossing,
subtracting $P^0(\vec{k}_t)$ adds a grid error and CURRENT_INT has the smaller grid error. The grid
error from subtracting $P^0(\vec{k}_t)$ is largest when the crossing itself is a grid point, which
should be avoided in general: at that point $P^0(\vec{k}_t)$ jumps each time $\vec{A}(t)$ changes
sign. Specifically for graphene, this would happen on a Monkhorst-Pack grid of $N \times N \times 1$
points with $N$ an odd multiple of 3.

Most of the observables listed above include summation over the MPI ranks, so setting higher
(non-default) value of
[MD](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.PRINT.CURRENT_INT.EACH.MD) can help reduce the
communication time when smaller timestep resolution of observables is sufficient.
