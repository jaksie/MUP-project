# Wave Propagation over a Shelf

The MUP project compares two shallow-water solvers, PyMPDATA and TrixiShallowWater, for wave propagation over a flat bed and a shelf. The analysis covers the arrival time and amplitude of the first wave crest, wave speed over a flat bed, and the effects of grid resolution and time step.

- [Simulation notebook](src/project.ipynb)
- [Report](report/report.qmd)
- [Presentations](presentation/)

The [GitHub Actions workflow](.github/workflows/render.yml) runs the notebook, renders the documents with Quarto, and uploads the PDFs as artifacts.

## References

- The solver comparison uses shared settings and sampling points, following the [PyMPDATA–Trixi advection comparison](https://github.com/open-atmos/PyMPDATA/blob/main/examples/PyMPDATA_examples/trixi_comparison/advection_comparison.ipynb).
- The DGSEM fluxes and time integrator follow the [TrixiShallowWater lake-at-rest example](https://github.com/trixi-framework/TrixiShallowWater.jl/blob/main/examples/structured_2d_dgsem/elixir_shallowwater_well_balanced.jl).
