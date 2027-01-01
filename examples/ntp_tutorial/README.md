# A particle-bed fuel element for nuclear thermal propulsion

The example follows one of the 37 fuel elements in Ludewig et al.'s Design 1.
Hydrogen enters the plenum, flows through the cold frit, the fuel bed and the
hot frit, and leaves through the chamber. At 1 GW total power, the main
question is how to distribute the flow along the cold frit so that the fuel
bed heats each stream by the same amount.

| Stage | Calculation |
|---|---|
| [1. Closures](01_closures/README.md) | Check the hydrogen properties and compare packed-bed pressure drops with 46 air measurements. |
| [2. Element](02_element/README.md) | Compare the cold flow split and the fuel temperature at 5 % power with Darcy and Navier-Stokes momentum equations. |
| [3. Coupled solution](03_ludewig_anchor/README.md) | Solve for the cold-frit resistance with the flow, then hold it fixed during a power perturbation. |
| [4. Segregated solution](04_navier_stokes/README.md) | Match the slice flows with SIMPLE and PIMPLE and resolve turbulence in the channels. |
| [5. Three dimensions](05_element_3d/README.md) | Compare the half element with the axisymmetric calculation and apply a transverse power gradient. |

## Running the examples

Build OpenPronghorn in the MOOSE environment. From the repository root, run

```bash
make -j 4
export PATH="$PWD:$PATH"
cd examples/ntp_tutorial
python3 run_suite.py --only 01
```

The scripts use NumPy and Matplotlib. The mesh and field plots also use
netCDF4. Run each stage's commands from its directory. The `common` directory
holds the shared mesh, fluid and physics inputs.

```bash
python3 run_suite.py --list
python3 run_suite.py --max-ranks 8
python3 run_suite.py --only 04 --select 04_simple_flow
```

The default suite covers all five stages. It runs prerequisites automatically
and writes logs under `suite_logs`, with results in `suite_results.md` and
`suite_results.csv`. Use `--exe` for another build, `--mpirun` for a different
MPI launcher and `--long` for the additional power tilts and resolved channel
calculations. Some of the 3-D cases take more than an hour. Adjust `--timeout`
in seconds for those runs. Plots and solver output are generated locally.

The uniform-frit continuation cases deliberately stop when the step reaches
its minimum. The runner checks the last converged power fraction. The other
cases must finish normally. A failed steady solve alone cannot establish
physical instability.

## Scope of the comparison

The coupled calculation gives a mixed outlet temperature of 2989.4 K and a
peak fuel temperature of 3193 K. The segregated calculation resolves pressure
recovery in the plenum. It needs a different cold-frit profile to carry the
same power, even though its mixed outlet temperature is within 1 K.

The 30 K inlet extrapolates an ideal-gas property model. The pressure-drop
measurements in stage 1 are for air. They do not validate heat transfer to
hydrogen or the predicted fuel temperatures. See [the equations and modeling
assumptions](THEORY.md) for the applicable ranges and the treatment of the
two energy equations.
