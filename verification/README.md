# Verification

Units are tonne, mm, s, MPa. The summary of the results is in the [main README](../README.md#verification).

| Path | Content |
|---|---|
| `material_point/` | Fortran drivers that call the VUMAT directly, and Python checks |
| `abaqus_elements/` | Nine single C3D8R elements of 32 mm for Abaqus/Explicit |
| `results/` | Logs of the last run with the published VUMAT |
| `figures/` | Figures of all tests |

## Material-point tests

Needs Intel Fortran, python with numpy, and `vaba_param_dp.inc` from your Abaqus installation (not included here).

```
export ABQ_INC=<Abaqus installation>/SMAUsubs/PublicInterfaces
bash material_point/run_all.sh            # all tests
bash material_point/run_all.sh formal     # one group: reference, formal or strength
```

| File | Purpose |
|---|---|
| `driver.f90` | Strain paths, with zero or constant lateral stress |
| `reference.py` | Independent integration of the rate equations (fourth-order Runge-Kutta in small steps), static cases |
| `ref_rate.py` | Independent integration of the viscoplastic equation, rate-dependent cases |
| `seq.f90`, `formal.py` | Yield surface, objectivity, flow direction, large increments, convergence, energy |
| `path.f90`, `strength.py` | Strength on nine stress paths, rate effects, fracture energy |
| `props30.txt`, `props30r.txt` | Constants for 30 MPa without and with rate effects |

`formal.py` contains its own yield function, written with principal stresses and separately from the VUMAT.

## Abaqus elements

```
bash abaqus_elements/run.sh
```

runs `cscm_elem.inp` with the VUMAT, reads the element histories and compares the static cases with the reference integration.

| Element | Case | Rate effects | `EFFMOD` |
|---|---|---|---|
| 1 `UT` | Uniaxial tension | off | yes |
| 2 `UC` | Uniaxial compression | off | yes |
| 3 `USTR` | Uniaxial strain compression | off | yes |
| 4 `SHEAR` | Shear at constant volume | off | yes |
| 5 `CYC` | Tension, then compression | off | yes |
| 6, 7 `UTR`, `UCR` | Uniaxial tension and compression | on | yes |
| 8, 9 `UTN`, `UCN` | Uniaxial tension and compression | off | no |

## Further figures

| Figure | Content |
|---|---|
| [`objnormal.png`](figures/objnormal.png) | Objectivity and flow direction |
| [`isoerror.png`](figures/isoerror.png) | Error of large strain increments |
| [`convergence.png`](figures/convergence.png) | Error against the increment size |
| [`ratecurves.png`](figures/ratecurves.png) | Stress–strain curves at 0.1–100 /s |
| [`rateerror.png`](figures/rateerror.png) | Error against strain rate and time increment |
| [`ucr.png`](figures/ucr.png) | Abaqus element in compression at 1 /s |
| [`conversion.png`](figures/conversion.png) | Conversion to particles in a block under impact |
| [`caplaw.png`](figures/caplaw.png) | Cap hardening law |
| [`active.png`](figures/active.png) | Calculation time against the share of active points |
