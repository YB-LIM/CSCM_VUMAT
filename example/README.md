# Example: car against a reinforced concrete wall at 80 km/h

Description and results are in the [main README](../README.md#example-frontal-impact-comparison-with-concrete-damaged-plasticity).

1. Get the car model from your Abaqus installation. It is the Abaqus/Explicit performance benchmark E1 and is not included here:

   ```
   abaqus fetch job=e1
   ```

2. Put `e1.inp` next to `make_model.py` and build both models (python with numpy):

   ```
   python make_model.py
   ```

3. Run them from their folders `E1W_CSCM` and `E1W_CDP`:

   ```
   abaqus job=E1W_CSCM user=cscm_vumat_deletion.for double=both cpus=N
   abaqus job=E1W_CDP double=both cpus=N
   ```

| File | Content |
|---|---|
| `make_model.py` | Wall, reinforcement, ground, contact, step and output; reads the car from `e1.inp` |
| `cdp_material.inc` | CDP input, fitted to the static uniaxial response of the CSCM VUMAT |
| `gif/` | Animations |
| `figures/` | Material curves and wall response |

In the animations the frames before 0 ms show the car approaching at constant speed. The calculation starts at contact.
