# Reproducing the manuscript figures

Run the commands from the repository root. The manifest records Julia 1.12.6. All model inputs are defined in the source. A checkout and Julia suffice to run the tests and calculations offline.

```sh
julia --project=. test/runtests.jl
julia --project=. scripts/reproduce.jl
```

The second command runs the five drivers in separate Julia processes. They write 14 CSV tables to `figures/data/` and check flux conservation, factor reconstruction and analytic limits where applicable. Each driver accepts an optional output directory. For example, `julia --project=. scripts/spin_mixing_example.jl my-results` runs only the delta-layer calculation.

## Figure guide

The numbering follows the revised manuscript. The final column names the numerical output files, with the common `.csv` suffix omitted.

| Fig. | Model | Driver in `scripts/` | Data used in the figure |
| --- | --- | --- | --- |
| 1 | Single ferromagnetic slab and delta layer | Schematic in `figures/fig_single_fm_stack.tex` | Drawn directly in TikZ |
| 2 | FM/NM/FM spin valve, 96 analyser angles at fixed spacer length | `spin_valve_angle.jl` | `lead_fm_nm_fm_lead_angle` |
| 3 | Single magnetic delta layer and a noncollinear pair | `spin_mixing_example.jl` | `spin_mixing_sheet`, `spin_mixing_factor_path` |
| 4 | Magnetic insulating barrier | `interface_applications.jl` | `magnetic_barrier`, `magnetic_barrier_factors` |
| 5 | Reflection amplitudes and spin-mixing conductance in the complex plane | `interface_applications.jl` | `magnetic_barrier_discs`; the row at infinite width is the analytic half-space limit |
| 6 | Barrier with an interfacial Rashba term | `interface_applications.jl` | `rashba_interface_factors` |
| 7 | Orbital dipole and quadrupole conversion | `orbital_conversion.jl` | Single-layer curves use the analytic formulas in the TeX source; `orbital_factor_path` supplies the tilted pair |
| 8 | Model Co/Pt bilayer with orbital and spin degrees of freedom | `spin_orbital_bilayer.jl` | `bilayer_factors`, `bilayer_profile` |

Four additional tables support the text. `spin_mixing_thin_layer` and `spin_mixing_pair_thin_layer` check the rectangular-to-delta limits. `rashba_tangent_errors` checks the weak-interface reflection formula in Appendix D. `bilayer_soc` gives the interface moments and integrated Co exchange torque with atomic spin–orbit coupling in neither layer, either layer alone or both.

## Render the figures

After generating the tables in their default directory, run

```sh
bash render_tikz_figures.sh
```

Rendering requires Bash, `latex`, `dvips`, `epstopdf`, Latin Modern, the LaTeX `preview` package, TikZ and PGFPlots with compatibility level 1.18. The renderer writes 13 PDFs to `figure-pdfs/`. Five of the eight manuscript figures pair a separate stack schematic with a plot. The renderer preserves the manuscript filenames, including `fig4_spin_valve_weyl_angle.pdf` for the plot in Fig. 2.

## Reading the outputs

The transfer matrix maps right amplitudes to left amplitudes, with the forward channels first. For incidence from the left, `scattering_blocks(T).tp` gives transmission and `.r` gives reflection. Factor-table stages 0–3 correspond to I, N, AN and KAN. Each marker uses the same input specification, and the final marker describes the full device. The plotted radii are the inverse hyperbolic tangents of the reflection singular values. The diagonal entries of the Iwasawa A factor are basis dependent.

In the spin tables, `px`, `py` and `pz` give the conditional transmitted polarisation. Multiplication by the transmission probability gives the transmitted spin current density in units of the incident angular-momentum flux. In the barrier factor tables, `density_*` is the local spin density at the interface and `flow_*` is the normalised spin current density in the incident lead. The bilayer factor moments refer to the outer Pt-side lead plane. The spatial profile places the internal Pt/Co interface at `z=0`.

The spin and crystal-field examples apply the Cholesky construction to a real symplectic matrix in standing-wave coordinates. The spin–orbital bilayer uses the complex current-preserving factorisation in its own driver. [Tam’s Cholesky algorithm](https://doi.org/10.1016/j.aml.2006.03.001)
