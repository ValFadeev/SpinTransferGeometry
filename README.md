# SpinTransferGeometry

Julia companion to Valentin Fadeev’s *Geometric aspects of spin transport in magnetic multilayers*. The examples connect the transmission eigenvalues of a coherent stack to its spin and orbital observables. Each factor diagram solves the scattering problem for the successive products I, N, AN and KAN. [Manuscript on arXiv](https://arxiv.org/abs/2606.03041)

From the repository root, run the calculations with Julia 1.12.6 and render the figures with LaTeX.

```sh
julia --project=. scripts/reproduce.jl
bash render_tikz_figures.sh
```

The first command generates the numerical tables from the model parameters using Julia’s standard library. The second renders the artwork for all eight figures. The [reproduction guide](REPRODUCING.md) maps each figure to its script and lists the tests and rendering requirements.

To obtain the two Cartan radii at the parallel configuration of the spin valve in Fig. 2, start Julia with `julia --project=.` and run

```julia
using SpinTransferGeometry
device = lead_fm_nm_fm_lead(analyzer_angle=0)
T = transfer_matrix(device, 0.35 + 1e-8im)
weyl_coordinates(T)  # approximately [0.525717, 0.474620]
```
