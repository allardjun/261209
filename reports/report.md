# An anchored disordered peptide near a charged cylinder

A minimal OpenMM + CALVADOS simulation, with validation.

## Summary

We simulate Histatin 5 (Hst5), a 24-residue disordered peptide, with one end tethered next to a long charged cylinder.
The peptide uses the CALVADOS 2 coarse-grained model [1, 2].
Each residue is one bead.
OpenMM runs the dynamics [3].

Every main piece is built twice: once with the package API and once from scratch.
The two versions agree.
The free peptide matches its measured size.
The anchor and the cylinder sample the right Boltzmann distributions.

*Status: draft.
The long simulations are still running; results will be added when they finish.*

## The model

### The peptide

CALVADOS 2 is a one-bead-per-residue model for disordered proteins [1, 2].
It has three terms.

- **Bonds.** Neighbouring beads are joined by stiff harmonic springs (rest length 0.38 nm, spring constant 8033 kJ mol⁻¹ nm⁻²).
- **Short-range contacts.** Each pair of beads interacts through the Ashbaugh–Hatch potential [4].
  It is a Lennard-Jones potential whose attractive part is scaled by a "stickiness" λ.
  Each residue type has its own size σ and stickiness λ, fitted to experiments [1, 2].
  The energy scale is 0.2 kcal mol⁻¹ and the cutoff is 2 nm.
- **Charges.** Charged beads interact through a screened Coulomb (Debye–Hückel) potential, cut off at 4 nm.
  Lys and Arg carry +1, Asp and Glu carry −1.
  His carries a fractional charge set by the pH.
  The chain ends carry +1 (N-terminus) and −1 (C-terminus).

We use the conditions of the Hst5 X-ray scattering experiment [5]: 293 K, 150 mM salt, pH 7.5.
The Bjerrum length is then 0.71 nm and the Debye screening length is 0.79 nm.
Hst5 has net charge +5.2 at this pH.

### The anchor

The N-terminal bead is tied to a fixed point by a harmonic spring, U = ½ k |r − r₀|².
We use k = 10⁴ kJ mol⁻¹ nm⁻², similar to the bond stiffness.
The bead then wanders only 0.027 nm (root-mean-square) from the anchor point.
The anchor point sits 1 nm above the cylinder surface.

### The cylinder

The cylinder is infinitely long, with radius R = 5 nm.
Its surface carries a uniform charge density σ, in units of e nm⁻².
Its default value is −0.2 e nm⁻², so it attracts the positively charged peptide.

The cylinder acts on each bead through two terms.

- **A wall.** A purely repulsive Weeks–Chandler–Andersen wall stops beads entering the cylinder.
  Its length scale is the bead radius, and its energy scale matches the peptide model.
- **Electrostatics.** A bead with charge q at distance ρ from the axis has energy U = q A K₀(κρ).
  Here K₀ is a modified Bessel function and κ is the inverse Debye length.

The amplitude A depends on whether salt can enter the cylinder.
CALVADOS treats every charge as sitting in salt water.
If we build the cylinder from CALVADOS-style point charges and add up their screened potentials, we get A = 4π ℓ_B k_BT σ R I₀(κR).
This is our default, because it matches the peptide model exactly.
A cylinder that keeps salt out gives instead A = 4π ℓ_B k_BT σ / (κ K₁(κR)), from the linearised Poisson–Boltzmann equation [6].
The two agree for thin cylinders.
For thick cylinders the default is half as strong, because the surface charge is screened from both sides.
The code switches between them with one flag (`CylinderParams.salt_inside`).

OpenMM's expression language has no Bessel functions.
So we tabulate φ(ρ) once and let OpenMM interpolate it with a cubic spline.

### Dynamics

We integrate Langevin dynamics with a 10 fs time step and a friction of 0.01 ps⁻¹, the CALVADOS defaults.
Each long run has 2 ns of equilibration and 200 ns of sampling, saved every 20 ps (10⁴ frames).
Error bars are standard errors from block averaging [7].

## Two ways to build each piece

The project brief asks for both the package API and a from-scratch version wherever there is a choice.
The table lists each pair.

| Piece | Package API | From scratch |
|---|---|---|
| Peptide forces | `calvados.sim.Sim.build_system()` | Bonds, Ashbaugh–Hatch and Debye–Hückel written directly as OpenMM forces |
| Debye–Hückel constants | `calvados.interactions.genParamsDH` | CODATA constants from `scipy.constants` |
| Integrator | OpenMM `LangevinMiddleIntegrator` [8] | BAOAB Langevin splitting [9] as an OpenMM `CustomIntegrator` |
| Run loop | CALVADOS `Sim.simulate()` (writes DCD) | Our loop over an OpenMM `Context` (writes NumPy arrays) |
| Rg analysis | `calvados.analysis.calc_rg` via MDAnalysis | NumPy |
| Error bars | CALVADOS `BlockAnalysis` | Our block-doubling estimate |
| Cylinder field | Explicit point charges on the surface | Closed-form Bessel-function result |

We call the two complete routes the **CALVADOS pipeline** and the **ab initio pipeline**.
The anchor and cylinder forces are shared, since neither package provides them.

## Validation

*Pending: this section will be written once the long runs finish.
Quick-check results are already in [`data/validation.json`](data/validation.json).*

## References

1. Tesei G, Schulze TK, Crehuet R, Lindorff-Larsen K. Accurate model of liquid–liquid phase behavior of intrinsically disordered proteins from optimization of single-chain properties. *Proc Natl Acad Sci USA* 118, e2111696118 (2021). [doi:10.1073/pnas.2111696118](https://doi.org/10.1073/pnas.2111696118)
2. Tesei G, Lindorff-Larsen K. Improved predictions of phase behaviour of intrinsically disordered proteins by tuning the interaction range. *Open Res Eur* 2, 94 (2022). [doi:10.12688/openreseurope.14967.2](https://doi.org/10.12688/openreseurope.14967.2)
3. Eastman P, et al. OpenMM 8: Molecular dynamics simulation with machine learning potentials. *J Phys Chem B* 128, 109–116 (2024). [doi:10.1021/acs.jpcb.3c06662](https://doi.org/10.1021/acs.jpcb.3c06662)
4. Ashbaugh HS, Hatch HW. Natively unfolded protein stability as a coil-to-globule transition in charge/hydropathy space. *J Am Chem Soc* 130, 9536–9542 (2008). [doi:10.1021/ja802124e](https://doi.org/10.1021/ja802124e)
5. Cragnell C, Durand D, Cabane B, Skepö M. Coarse-grained modeling of the intrinsically disordered protein Histatin 5 in solution: Monte Carlo simulations in combination with SAXS. *Proteins* 84, 777–791 (2016). [doi:10.1002/prot.25025](https://doi.org/10.1002/prot.25025)
6. Stigter D. Interactions of highly charged colloidal cylinders with applications to double-stranded DNA. *Biopolymers* 16, 1435–1448 (1977). [doi:10.1002/bip.1977.360160705](https://doi.org/10.1002/bip.1977.360160705)
7. Flyvbjerg H, Petersen HG. Error estimates on averages of correlated data. *J Chem Phys* 91, 461–466 (1989). [doi:10.1063/1.457480](https://doi.org/10.1063/1.457480)
8. Zhang Z, Liu X, Yan K, Tuckerman ME, Liu J. Unified efficient thermostat scheme for the canonical ensemble with holonomic or isokinetic constraints via molecular dynamics. *J Phys Chem A* 123, 6056–6079 (2019). [doi:10.1021/acs.jpca.9b02771](https://doi.org/10.1021/acs.jpca.9b02771)
9. Leimkuhler B, Matthews C. Rational construction of stochastic numerical methods for molecular sampling. *Appl Math Res Express* 2013, 34–56 (2013). [doi:10.1093/amrx/abs010](https://doi.org/10.1093/amrx/abs010)
