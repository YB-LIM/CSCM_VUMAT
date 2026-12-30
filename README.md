# CSCM VUMAT: Continuous Surface Cap Model for concrete in Abaqus/Explicit

A vectorised Abaqus/Explicit user subroutine (VUMAT) of the Continuous Surface Cap Model (CSCM), a concrete model widely used for vehicle impact on concrete structures. It is written from the equations published by the Federal Highway Administration (FHWA) [1].

**Developer:** Youngbin LIM, developed with Claude<br>
**Questions:** [open an issue](https://github.com/YB-LIM/CSCM_VUMAT/issues) in this repository

> [!IMPORTANT]
> **This is not an official Dassault Systèmes code. Your use of the code is at your sole risk. Do not contact 3DS support for this code.** See the [Disclaimer](#disclaimer).

![80 km/h frontal impact on a reinforced concrete wall](example/gif/impact.gif)

## Contents

1. [Repository](#repository)
2. [Quick start](#quick-start)
3. [Theory](#theory)
4. [Implementation](#implementation)
5. [Verification](#verification)
6. [Example: Frontal impact, comparison with Concrete Damaged Plasticity](#example-frontal-impact-comparison-with-concrete-damaged-plasticity)
7. [Assumptions and limits](#assumptions-and-limits)
8. [Disclaimer](#disclaimer)
9. [License](#license)
10. [References](#references)

## Repository

| Path | Content |
|---|---|
| [`code/cscm_vumat.for`](code/cscm_vumat.for) | The VUMAT: 38 constants, 32 state variables |
| [`code/cscm_vumat_deletion.for`](code/cscm_vumat_deletion.for) | The same routine with a deletion rule (damage and strain) and strain records: 39 constants, 47 state variables. Used in the example |
| [`code/cscm_params.py`](code/cscm_params.py) | Default constants from the cylinder strength; prints the Abaqus material block |
| [`verification/`](verification) | Material-point drivers, independent reference integration, single-element Abaqus input, result logs and figures |
| [`example/`](example) | Car against a reinforced concrete wall: build script, CDP material, figures and animations |

## Quick start

**Units are tonne, mm, s, MPa.** The routine is for solid elements with three direct and three shear stress components, for example C3D8R, and for the particles created from them. Run it in double precision.

1. Create the material block, here for a cylinder strength of 30 MPa, 19 mm aggregate and rate effects on:

   ```
   python code/cscm_params.py 30 19 1
   ```

2. Paste the printed block into the input file:

   ```
   *MATERIAL, NAME=CONCRETE
   *DENSITY
   2.4e-09,
   *USER MATERIAL, CONSTANTS=38, EFFMOD
   11459.6134, 12551.0052, 14.513941, 0.2965442, 10.5, 0.01929, 0.74735, 0.001114318
   0.17, 0.0705697, 0.66, 0.001387278, 0.16, 0.0705697, 5, 90.543191
   0.05, 0.00025, 3.49e-07, 100, 6.84062999, 0.1, 0.0684062999, 0.0684062999
   5, 1, 0, 0.000100342991, 0.78, 6.17603543e-05, 0.48, 21.45399
   21.45399, 1, 1, 1, 0, 0.99
   *DEPVAR
   32,
   ```

3. Run:

   ```
   abaqus job=my_job user=cscm_vumat.for double=both
   ```

What to do with fully damaged elements:

| Option | Keywords | Rule |
|---|---|---|
| Keep the elements | `*DEPVAR` | Residual stiffness of 0.1 % (damage at most 0.999) |
| Delete, damage only | `*DEPVAR, DELETE=23` | Deleted when the damage reaches constant 38 |
| Delete, damage and strain | `*DEPVAR, DELETE=23` with `cscm_vumat_deletion.for` | Deleted when the damage reaches constant 38 **and** the maximum principal strain reaches constant 39 |
| Convert to SPH particles | `*DEPVAR, CONVERT=23` and `*SECTION CONTROLS, ELEMENT CONVERSION=YES, CONVERSION CRITERION=USER` | Converted when the damage reaches constant 38; the particles keep the VUMAT and its state variables |

Always keep the `EFFMOD` parameter. With it the VUMAT returns the undamaged moduli and the time increment stays at its elastic, stable value. In a 32 mm element under uniaxial compression the element time increment was 6.1–6.3 × 10⁻⁶ s with `EFFMOD`, and it grew to 1.9–2.0 × 10⁻⁵ s without it as the element softened.

## Theory

Compression is positive in all equations. Abaqus stresses are tension positive and are converted inside the VUMAT.

### Structure of the model

The undamaged stress $`\sigma^{vp}`$ carries plasticity and rate effects. A scalar damage $`d`$ then reduces all components:

| No. | Equation | Meaning |
|:---|:---|:---|
| (1) | $`\displaystyle \Delta\varepsilon_{ij}=\Delta\varepsilon^{e}_{ij}+\Delta\varepsilon^{p}_{ij}`$ | Elastic and plastic strain |
| (2) | $`\displaystyle \sigma^{vp}_{ij}=K\,\varepsilon^{e}_{kk}\,\delta_{ij}+2G\,e^{e}_{ij}`$ | Undamaged stress |
| (3) | $`\displaystyle \sigma_{ij}=(1-d)\,\sigma^{vp}_{ij}`$ | Stress passed to the element |

The yield function uses three stress invariants, with $`P`$ the pressure and $`S_{ij}`$ the deviatoric stress:

| No. | Equation | Meaning |
|:---|:---|:---|
| (4) | $`\displaystyle J_1=\sigma_{kk}=3P`$ | First invariant |
| (5) | $`\displaystyle J_2'=\tfrac{1}{2}\,S_{ij}S_{ij}`$ | Second deviatoric invariant |
| (6) | $`\displaystyle J_3'=\tfrac{1}{3}\,S_{ij}S_{jk}S_{ki}`$ | Third deviatoric invariant |
| (7) | $`\displaystyle f=J_2'-\Re^2\,F_f^2\,F_c=0`$ | Yield function |

### Shear failure surface and cap

| No. | Equation | Meaning |
|:---|:---|:---|
| (8) | $`\displaystyle F_f(J_1)=\alpha-\lambda\,e^{-\beta J_1}+\theta J_1`$ | Shear failure surface |
| (9) | $`\displaystyle F_c(J_1,\kappa)=1-\left(\frac{J_1-\kappa}{X(\kappa)-\kappa}\right)^{2}`$ | Cap, for $`J_1>\kappa`$ ; otherwise $`F_c=1`$ |
| (10) | $`\displaystyle X(\kappa)=\kappa+R\,F_f(\kappa)`$ | Cap tip |

$`F_f`$ grows with pressure. $`F_c`$ closes the surface at high pressure between $`\kappa`$ and the cap tip $`X(\kappa)`$. The tension apex is the point where $`F_f=0`$. Compaction moves the cap to higher pressure, while the shear surface stays fixed.

<img src="verification/figures/meridian.png" width="480" alt="Yield surface in the meridian plane">

### Shape in the deviatoric plane

The Rubin function $`\Re`$ [2] is the ratio of the strength at the current stress angle to the triaxial compression strength:

| No. | Equation | Meaning |
|:---|:---|:---|
| (11) | $`\displaystyle \Re=\frac{-b_1+\sqrt{b_1^2-4b_2b_0}}{2b_2}`$ | Rubin function |
| (12) | $`\displaystyle \sin3\hat\beta=\frac{3\sqrt3\,J_3'}{2\,(J_2')^{3/2}}`$ | Stress angle |
| (13) | $`\displaystyle b_2=(\cos\hat\beta-a\sin\hat\beta)^2+b\sin^2\hat\beta`$ | Coefficient |
| (14) | $`\displaystyle b_1=a\,(\cos\hat\beta-a\sin\hat\beta)`$ | Coefficient |
| (15) | $`\displaystyle b_0=-\tfrac14\,(3+b-a^2)`$ | Coefficient |
| (16) | $`\displaystyle b=(2Q_1+a)^2-3`$ | Coefficient |
| (17) | $`\displaystyle Q_2a^2+\left[\sqrt3\,Q_2+2Q_1(Q_2-1)\right]a+2Q_1^2(Q_2-1)=0`$ | Equation for $`a\ge0`$ |

The strength ratios in torsion ( $`Q_1`$ ) and triaxial extension ( $`Q_2`$ ) depend on the pressure:

| No. | Equation | Meaning |
|:---|:---|:---|
| (18) | $`\displaystyle Q_i=\alpha_i-\lambda_i\,e^{-\beta_iJ_1}+\theta_iJ_1\le1`$ | Compressive pressure, $`J_1>0`$ , $`i=1,2`$ |
| (19) | $`\displaystyle Q_1=\frac{1}{\sqrt3},\quad Q_2=\frac12`$ | Tensile pressure, $`J_1\le0`$ |

The section is a triangle in tension, a rounded triangle at low pressure and nearly circular at high pressure.

<img src="verification/figures/deviatoric.png" width="480" alt="Sections of the yield surface in the deviatoric plane">

### Plastic flow and cap hardening

The flow is associated. The cap tip follows the plastic volume strain $`\varepsilon^p_v`$ , where $`W`$ is the largest possible compaction:

| No. | Equation | Meaning |
|:---|:---|:---|
| (20) | $`\displaystyle \Delta\varepsilon^{p}_{ij}=\Delta\lambda\,\frac{\partial f}{\partial\sigma_{ij}}`$ | Associated flow |
| (21) | $`\displaystyle \Delta\lambda\ge0,\quad f\le0,\quad \Delta\lambda\,f=0`$ | Loading and unloading conditions |
| (22) | $`\displaystyle \varepsilon^{p}_v=W\left[1-e^{-D_1(X-X_0)-D_2(X-X_0)^2}\right]`$ | Cap hardening law |
| (23) | $`\displaystyle \Delta\kappa=\frac{\max(\Delta\varepsilon^{p}_v,\,0)}{\partial\varepsilon^{p}_v/\partial\kappa}`$ | Cap movement |

### Damage

Brittle damage grows under tensile pressure and is driven by the maximum principal strain. Ductile damage grows under compressive pressure and is driven by an energy-type measure of stress and total strain [1, 3]. Here $`\sigma^p`$ is the stress returned to the yield surface.

| No. | Equation | Meaning |
|:---|:---|:---|
| (24) | $`\displaystyle \tau_b=\sqrt{E}\ \varepsilon_{max}`$ | Brittle energy measure |
| (25) | $`\displaystyle d_b=\frac{0.999}{D}\left[\frac{1+D}{1+D\,e^{-C(\tau_b-r_{0b})}}-1\right]`$ | Brittle damage |
| (26) | $`\displaystyle \tau_d=\sqrt{\sigma^{p}_{ij}\,\varepsilon_{ij}}`$ | Ductile energy measure |
| (27) | $`\displaystyle d_d=\frac{d_{max}}{B}\left[\frac{1+B}{1+B\,e^{-A(\tau_d-r_{0d})}}-1\right]`$ | Ductile damage |
| (28) | $`\displaystyle d_{max}=0.999\,\min\left[1,\ \left(\frac{\sqrt{3J_2'}}{J_1}\right)^{1.5}\right]`$ | Largest ductile damage |

Under confinement $`d_{max}`$ is smaller than 0.999, which gives confined concrete its residual strength. The thresholds $`r_0`$ are stored when plastic compaction ends on the shear surface, so there is no damage while the cap compacts.

The constant $`recov`$ describes crack closure. With the default $`recov=0`$ the brittle damage is removed when the pressure becomes compressive:

| No. | Equation | Meaning |
|:---|:---|:---|
| (29) | $`\displaystyle d=\max(d_d,\ d_b)`$ | Tensile pressure, $`P<0`$ |
| (30) | $`\displaystyle d=\max(d_d,\ recov\cdot d_b)`$ | Compressive pressure, $`P\ge0`$ |

### Fracture energy and element size

The softening parameters $`C`$ and $`A`$ are calculated in every element from its size $`L`$ , so that the dissipated energy per unit area equals $`G_f`$ :

| No. | Equation | Meaning |
|:---|:---|:---|
| (31) | $`\displaystyle C=\frac{r_{0b}\,L}{G_f}\,\frac{(1+D)\ln(1+D)}{D}`$ | Brittle softening parameter |
| (32) | $`\displaystyle A=\tfrac12\left(m+\sqrt{m^2+4n}\right)`$ | Ductile softening parameter |
| (33) | $`\displaystyle m=\frac{2L\,r_{0d}}{G_f}\,\frac{(1+B)\ln(1+B)}{B}`$ | Coefficient |
| (34) | $`\displaystyle n=\frac{2L}{G_f}\,\frac{1+B}{B}\int_0^B\frac{\ln(1+x)}{x}\,dx`$ | Coefficient |

$`G_f`$ is interpolated between tension $`G_{ft}`$ , shear $`G_{fs}`$ and compression $`G_{fc}`$ , with $`p`$ = `pwrt` in tension and `pwrc` in compression:

| No. | Equation | Meaning |
|:---|:---|:---|
| (35) | $`\displaystyle G_f=G_{fs}+\left(\frac{\lvert J_1\rvert}{\sqrt{3J_2'}}\right)^{p}\left(G_{ft,fc}-G_{fs}\right)`$ | Fracture energy of the stress state |

### Strain-rate effects

The stress lies between the elastic trial stress and the plastic stress [1, 4]:

| No. | Equation | Meaning |
|:---|:---|:---|
| (36) | $`\displaystyle \sigma^{vp}=(1-\gamma)\,\sigma^{trial}+\gamma\,\sigma^{p}`$ | Viscoplastic stress |
| (37) | $`\displaystyle \gamma=\frac{\Delta t}{\eta+\Delta t}`$ | Viscoplastic fraction |
| (38) | $`\displaystyle \dot\varepsilon=\sqrt{\tfrac23\,\dot e_{ij}\,\dot e_{ij}}`$ | Effective strain rate |
| (39) | $`\displaystyle \eta_t=\eta_{0t}\,/\,\dot\varepsilon^{\,N_t}`$ | Fluidity in tension |
| (40) | $`\displaystyle \eta_c=\eta_{0c}\,/\,\dot\varepsilon^{\,N_c}`$ | Fluidity in compression |
| (41) | $`\displaystyle E\,\dot\varepsilon\,\eta\le\text{overstress limit}`$ | Limit at high strain rate (`overt`, `overc`) |

The start of damage and the fracture energy grow with the same overstress:

| No. | Equation | Meaning |
|:---|:---|:---|
| (42) | $`\displaystyle r_0=r_s\left(1+\frac{E\,\dot\varepsilon\,\eta}{r_s\sqrt E}\right)`$ | Start of damage; $`r_s`$ is the static threshold |
| (43) | $`\displaystyle G_f^{vp}=G_f\left(\frac{r_0}{r_s}\right)^{repow}`$ | Fracture energy |

<img src="verification/figures/dif.png" width="480" alt="Ratio of dynamic to static undamaged strength against strain rate">

*Ratio of dynamic to static undamaged strength of the model, 30 MPa concrete, default constants.*

## Implementation

![Calculation flow of the VUMAT](verification/figures/flow.png)

### Return mapping

The returned stress is the closest point of the yield surface (7):

| No. | Equation | Meaning |
|:---|:---|:---|
| (44) | $`\displaystyle \frac{(J_1^{tr}-J_1)^2}{18K}+\frac{(S^{tr}_{ij}-S_{ij})(S^{tr}_{ij}-S_{ij})}{4G}\ \rightarrow\ \min`$ | Closest point in the elastic energy norm |

The material is isotropic, so the trial and the returned stress have the same principal axes and three invariants are sufficient. A point of the surface is given by two angles: $`\varphi`$ along the meridian and $`\psi`$ , the Lode angle (0 on the compression meridian, 60° on the tension meridian).

| No. | Equation | Meaning |
|:---|:---|:---|
| (45) | $`\displaystyle J_1=\kappa+(X-\kappa)\sin\varphi,\quad \sqrt{J_2'}=\Re F_f\cos\varphi`$ | Cap, $`\varphi>0`$ |
| (46) | $`\displaystyle J_1=\kappa+(X-\kappa)\,\varphi,\quad \sqrt{J_2'}=\Re F_f`$ | Shear surface, $`\varphi\le0`$ |

- Newton iteration for $`\varphi`$ , $`\psi`$ and $`\kappa`$ with the second derivatives of the surface.
- Every iterate lies on the yield surface, so $`f=0`$ holds after any number of iterations. Three iterations are used.
- The compression corner is the bound $`\psi=0`$ and the cap tip is $`\varphi=90°`$ . No separate surfaces are needed. The tension apex is treated on its own.

![Return to the yield surface](verification/figures/return.png)

### Vectorised coding

- Stress components are written out one by one. The calculation loops over the block contain no data-dependent `IF`, no inner `DO` and no `CALL`: conditions are 0/1 factors with `MERGE`.
- Iteration and subincrement loops are outside the block loops.
- Points that have never yielded and stay inside a lower bound of the surface get only the elastic update. The active points are packed into dense arrays.
- Measured per material point and call, with blocks of 512 points and Intel Fortran: 34 ns for elastic points and about 420 ns for active points at a strain increment of 2 × 10⁻⁵. The SIMD code is about 3 times faster than the same source without vectorisation.

### Subincrements and start of damage

- The number of subincrements depends only on the strain increment of the point itself: steps of 2 × 10⁻⁵ before damage starts (up to 256) and 6 × 10⁻⁵ afterwards (up to 64). The result of a point does not depend on the other points of the block.
- The threshold $`r_0`$ is stored once and controls the whole softening curve. First yielding and the start of damage are therefore located **inside** the increment, and the threshold does not depend on the increment size.

<img src="verification/figures/event.png" width="480" alt="Location of the start of damage inside a subincrement">

### Material constants

| No. | Constants | Meaning |
|---|---|---|
| 1–2 | `G`, `K` | Elastic moduli |
| 3–6 | `alpha`, `theta`, `lambda`, `beta` | Shear failure surface |
| 7–10 | `alpha1`, `theta1`, `lambda1`, `beta1` | Torsion ratio |
| 11–14 | `alpha2`, `theta2`, `lambda2`, `beta2` | Triaxial extension ratio |
| 15–19 | `R`, `X0`, `W`, `D1`, `D2` | Cap shape and hardening |
| 20–24 | `B`, `Gfc`, `D`, `Gft`, `Gfs` | Softening shape and fracture energies |
| 25–27 | `pwrc`, `pwrt`, `pmod` | Exponents of the fracture energy interpolation; exponent of $`d_{max}`$ in the ductile softening parameter |
| 28–33 | `eta0c`, `Nc`, `eta0t`, `Nt`, `overc`, `overt` | Rate effects and overstress limits |
| 34–36 | `Srate`, `repow`, `irate` | Shear fluidity ratio, fracture energy exponent, rate effects 0 / 1 |
| 37 | `recov` | Crack closure: 0 full recovery of stiffness, 1 none |
| 38 | `dconv` | Damage at which state variable 23 becomes 0 |
| 39 | `ecr` | Only `cscm_vumat_deletion.for`: maximum principal strain needed for deletion |

`cscm_params.py` calculates constants 1–35 from the cylinder strength with the default equations of the manual [1].

### State variables

| No. | Content |
|---|---|
| 1–6 | Undamaged stress (compression positive) |
| 7–12 | Total strain (tension positive) |
| 13 | Cap position κ |
| 14–17 | Brittle damage: static threshold, threshold with rate effects, energy measure, damage |
| 18–21 | Ductile damage: the same four values |
| 22 | Damage applied to the stress |
| 23 | Flag: 1 active, 0 delete or convert |
| 24 | Plastic volume strain (compaction positive) |
| 25–32 | Data of the return mapping for the next increment |
| 33–47 | Only `cscm_vumat_deletion.for`: strain and strain-rate records, listed at the top of the file |

## Verification

The VUMAT is called directly with prescribed strain or stress paths and compared with exact properties of the equations or with an independent integration in Python. Concrete of 30 MPa unless stated. How to repeat the tests: [`verification/README.md`](verification/README.md).

| Test | Compared with | Result |
|---|---|---|
| Stress invariants | $`f=0`$ (7) at 161,076 yielded states | Normalised residual at most 8.4 × 10⁻⁶ |
| Flow direction | $`\partial f/\partial\sigma`$ , 9,268 increments | 99 % within 3.4 × 10⁻⁵ degrees |
| Objectivity | Same path in rotated axes, 8,000 paths | All but one within 10⁻⁶ of the peak stress |
| Strength | Solution of $`f=0`$ (7), 9 paths, 6 strengths | Within 0.1 % |
| Large increments | Fine integration, 3 meridians | At most 0.6 % for increments up to 6 yield strains |
| Energy | Plastic work ≥ 0, damage never decreases | Satisfied in 1.8 million increments |
| Fracture energy | Input $`G_f`$ , elements of 16–128 mm | Within 0.4 % |
| Stress–strain curves | Reference integration | Within 0.2 %; combined tension and shear 3.6 % locally, 0.2 % on average |
| Rate effects | Reference integration, 0.1–100 /s | Within 0.3 % |
| Strain rate and time increment | Fine integration, 1–10,000 /s, 1–10 µs | Within 1.6 % for eight loading types |
| Abaqus elements | Reference integration, static cases | Within 1.1 % |

**Stress–strain curves against the reference integration**

![Stress-strain curves](verification/figures/reference.png)

**Stress invariants: returned states on the analytical surface**

![Stress invariant check](verification/figures/consistency.png)

**Strength on the yield surface, with the strength table of the manual [1]**

![Strength](verification/figures/strength.png)

**Fracture energy with different element sizes**

![Fracture energy](verification/figures/softening.png)

**Single C3D8R elements in Abaqus/Explicit**

![Single elements](verification/figures/elements.png)

## Example: Frontal impact, comparison with Concrete Damaged Plasticity

A passenger car hits a reinforced concrete wall at 80 km/h. The same model is run once with the CSCM VUMAT and once with the built-in Concrete Damaged Plasticity (CDP) model.

| Item | Value |
|---|---|
| Car | Abaqus/Explicit performance benchmark E1 (`abaqus fetch job=e1`), 1.33 t, 80 km/h |
| Wall | 2000 × 1200 × 200 mm, clamped at the bottom and both sides, 480,000 C3D8R elements of 10 mm |
| Reinforcement | 10 mm bars on both faces, vertical at 150 mm and horizontal at 200 mm, embedded truss elements |
| Concrete | Cylinder strength 30 MPa |
| CSCM | Default constants, **rate effects on**, deleted at damage ≥ 0.99 and maximum principal strain ≥ 5 % |
| CDP | Uniaxial curves and damage taken from the **static** CSCM response of a 10 mm element, **no rate effects**, deleted at 5 % cracking strain or 6.8 % crushing strain |
| Duration | 100 ms |

### Rear face of the wall

![Rear face of the wall, CSCM and CDP](example/gif/rear_face.gif)

### Damage and Mises stress

![Damage and Mises stress, CSCM and CDP](example/gif/damage_mises.gif)

### Close-up of the CDP wall

![Close-up of the CDP wall](example/gif/cdp_close_up.gif)

### Results

![Wall reaction force, deleted concrete and displacement](example/figures/wall_response.png)

*Wall reaction force as a moving average over 1.75 ms. The displacement is the largest value on the part of the rear face that is still connected to the supports; it drops when a piece of the CDP wall separates.*

| Result | CSCM (VUMAT) | CDP (built-in) |
|---|---|---|
| Peak wall reaction force | 2,220 kN at 17.8 ms | 1,030 kN at 10.8 ms |
| Deleted concrete at 100 ms | 2.8 kg (0.2 % of the wall) | 513 kg (45 % of the wall) |
| Largest rear face displacement | 31 mm | 216 mm |

Both walls stop the car. The CSCM wall keeps a local crack zone. The CDP wall breaks up in the impact zone and loses almost half of its elements.

### Why the results differ

![Material response of both models](example/figures/material_curves.png)

- **Same static curves.** In uniaxial tension and compression both models follow the same static stress–strain curve.
- **Rate effects.** At 1 /s the CSCM strength is about 40 % higher in both tension and compression. In the CSCM run almost the whole wall exceeded 1 /s during the first 30 ms. The CDP input here has no rate dependence.
- **Confined compression.** CSCM has a cap, so concrete compacts under high pressure. CDP has no cap and stays nearly elastic in uniaxial strain compression.

This is a comparison of two material models with these inputs, not a validation against a test. CDP can also be given rate-dependent curves, and the result depends on the deletion rule. The effect of the strain rate alone has not been separated here.

The input files are built with [`example/make_model.py`](example/make_model.py); see [`example/README.md`](example/README.md). The benchmark file `e1.inp` belongs to the Abaqus installation and is not included.

## Assumptions and limits

- **No comparison yet with concrete tests.** The verification shows that the VUMAT solves the published equations, not that the default constants fit a given concrete.
- Kinematic pre-peak hardening is not included. It has no effect with the default constants (NH = 1, CH = 0).
- The cap does not move back during dilation. In the published model it can.
- Damage starts when the plastic volume rate falls below 1 % of the plastic shear rate. The limit of 0.1 on the damage increment in [1] is not used, so that the result does not depend on the increment.
- With `recov = 0` the stored energy rises when a crack closes, because the stiffness returns at $`P=0`$ . This is part of the model.
- Very large strain increments with changes of direction are less accurate: up to 5 % error at 1000 /s with 10 µs and up to 8 % at 10,000 /s with 3 µs on random paths.
- In a small block test the total energy fell by 21–23 % while elements were converted to particles. Check the energy balance when you use conversion.
- The default constants give a low tensile strength for strong concrete (24 % below the table of the manual at 58 MPa) and a biaxial strength of 1.02 times the uniaxial strength at 30 MPa.
- Only solid elements with six stress components. No plane stress, shells or beams.
- Tested with Abaqus 2026 on Linux with Intel Fortran.

## Disclaimer

- **This is not an official Dassault Systèmes code.** It is not developed, reviewed, endorsed or supported by Dassault Systèmes or SIMULIA.
- **Your use of the code is at your sole risk.** The code is provided "as is", without warranty of any kind, express or implied, including fitness for a particular purpose. The developer is not liable for any damage or loss that results from its use.
- **Do not contact 3DS support for this code.** For questions, [open an issue](https://github.com/YB-LIM/CSCM_VUMAT/issues) in this repository.
- You are responsible for checking the code and the material constants for your own application before you use any result for design or safety decisions.

Abaqus and SIMULIA are trademarks of Dassault Systèmes. The names are used only to identify the software.

## License

[MIT License](LICENSE). Copyright (c) 2026 Youngbin LIM.

## References

1. Murray, Y.D. (2007). Report FHWA-HRT-05-062, Federal Highway Administration.
2. Rubin, M.B. (1991). Simple, Convenient Isotropic Failure Surface. *Journal of Engineering Mechanics*, 117(2), 348–369.
3. Simo, J.C. and Ju, J.W. (1987). Strain- and Stress-Based Continuum Damage Models. *International Journal of Solids and Structures*, 23(7).
4. Simo, J.C., Kennedy, J.G. and Govindjee, S. (1988). Non-Smooth Multisurface Plasticity and Viscoplasticity. *International Journal for Numerical Methods in Engineering*, 26, 2161–2185.
