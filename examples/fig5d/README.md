# Figure 5D — GPU tumor growth and oxygen

This example runs the C++/CUDA hybrid ABM with the original 390 × 390 grid,
seed 42, hourly time step, subtype parameters and oxygen solver. A generated
tissue mask, vessel locations, tumor seed and migration vectors replace the
original spatial inputs. Expect a qualitative comparison with the figure.
The exact trajectory can vary with hardware and thread count.

## Run

Use Linux with an NVIDIA GPU, CUDA toolkit (nvcc), a compatible C++17
compiler with OpenMP, Bash, curl, sha256sum and Python 3.6+ with Pillow.
The build downloads and checks nlohmann/json 3.11.1 on first use.
For offline builds place its single_include/nlohmann/json.hpp here as json.hpp.

From the repository root, on a GPU node with four CPU threads available:

```bash
cd examples/fig5d
python3 -m pip install Pillow  # if needed
./build.sh
python3 run.py
```

The default target is sm_80 (A30/A100). Set CUDA_ARCH before building for
other targets, for example CUDA_ARCH=sm_90 ./build.sh for H100.
On RED, load gcc/11.2.0 and cuda12.2/toolkit/12.2.2 first.
If Pillow is available only on a separate machine or login node, run
`python3 run.py --simulate-only` on the GPU. Then run
`python3 run.py --plot-only` with Pillow in the same directory, using the
same params.json and out/ snapshots. No GPU is needed for this second step.

## Read the output

Open **out/fig5d.png**. Columns show steps 5,000, 10,000, 15,000 and
20,000. Normal cells are blue, vessels red and boundary cells green.
Tumor colors use a hash of 22 autosomal copy numbers into ten colors.
Different karyotypes can share a color. The bottom row uses the model's
oxygen color scale, normalized to the vessel concentration (0.056 mM).
Set rd_csv to true in params.json for numeric oxygen maps.

run.py regenerates inputs/ on each run and replaces matching files in out/.
For a quick smoke test, set steps to 41 and output.every to 10 in
params.json. This checks rendering before substantial growth is expected.
