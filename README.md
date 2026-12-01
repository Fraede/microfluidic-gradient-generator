# Microfluidic Gradient Generator: Design, Model and CFD

A five-outlet "Christmas-tree" microfluidic gradient generator, designed in Autodesk Fusion,
modelled in Python, and simulated in Autodesk CFD 2027. After one calibration step the CFD
outlet concentrations land within 0.005 of the design targets (0.000, 0.250, 0.500, 0.750, 1.000).

Portfolio write-up: https://fraede.github.io/Portfolio/projects/microfluidic-gradient-generator/

## Results

| Outlet (bottom to top) | 1 | 2 | 3 | 4 | 5 |
| --- | --- | --- | --- | --- | --- |
| Target | 0.000 | 0.250 | 0.500 | 0.750 | 1.000 |
| CFD, first design (widths 80.490 / 107.977 / 114.363 um) | 0.000 | 0.222 | 0.499 | 0.776 | 1.000 |
| CFD, recalibrated design (widths 80.000 / 130.599 / 165.265 um) | 0.000 | 0.245 | 0.499 | 0.753 | 1.000 |

The first design assumed every junction mixes its streams perfectly. CFD showed the junctions
mix about 92-93% of the way. One mixing parameter (eta) in the network model captured this and
was used to re-optimise the channel widths.

## Repository layout

```
cad/GradientChip.py                    Fusion script: draws the chip and extrudes the fluid domain
model/gradient_network_model.py        Resistance-network model (perfect mixing at every junction)
model/partial_mixing_calibration.py    Adds the mixing parameter eta and re-optimises the widths
results/cfd_summaries/                 Autodesk CFD summary files for the three runs
results/figures/                       Fusion render, scalar contours, convergence plot
```

## How to reproduce

1. **Model.** `pip install numpy scipy`, then run `python3 model/gradient_network_model.py`
   (perfect-mixing design) and `python3 model/partial_mixing_calibration.py`
   (partial-mixing widths).
2. **Geometry.** In Fusion: Utilities > Add-Ins > Scripts and Add-Ins > add `cad/GradientChip.py`
   and run it in an empty design. Edit `WIDTH_UM` at the top of the script to change the
   widths. The script produces one solid body (the fluid domain).
3. **CFD (Autodesk CFD 2027).** Water, laminar, incompressible, steady state. Inlet normal
   velocity 0.05 mm/s into the domain with scalar 0 on one inlet and 1 on the other; 0 gage
   pressure on all five outlets; enable General Scalar under Solve > Physics > Advanced with a
   diffusion coefficient of 5e-6 cm^2/s; 20 um mesh; auto-stop when the time-averaged values
   flatten.

## Known limitations

- The mixing parameter eta is an effective value for the 20 um mesh. One probe-plane reading
  cannot separate real incomplete mixing from numerical diffusion; a finer-mesh run would.
- A straight-channel validation run gave a centreline velocity within about 1% of theory but a
  pressure gradient about 4% above it (not traced to a cause). The CFD inlet flow is 2.1% below
  the nominal 5.0e-7 cm^3/s.
- The diffusion coefficient is assumed (5e-6 cm^2/s), and nothing was fabricated or tested
  physically.
- The remaining error in the recalibrated run (about 0.005 at the inner outlets) is not explained.
