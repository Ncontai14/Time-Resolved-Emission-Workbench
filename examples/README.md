# Example data

| Files | Use and provenance |
| --- | --- |
| [`bryopsis/`](bryopsis/README.md) | Published *Bryopsis corticulans* LHCII photon counts and measured IRF for single and global fitting. The data are attributed to Petar H. Lambrev and shared under CC BY 4.0. The deposit has no corresponding steady-state spectrum for TRES/TRANES reconstruction. |
| `fitted_three_components.csv` | Maintainer-supplied fitted amplitudes and steady-state intensities for a separate spectral reconstruction example. Pair `A1`, `A2`, `A3` with `114.15`, `17.415`, `4.613` ns, respectively. The table belongs to a separate dataset from the Bryopsis measurements. |
| `synthetic_TRES.csv`, `synthetic_IRF.csv`, `synthetic_truth.json` | Project-generated validation data with known input lifetimes, provided under the project's MIT licence. |

The Workbench **TRES / TRANES** panel can load the fitted example directly. Choose the option to upload a fitted amplitude table, then load the bundled example and enter the three lifetimes above in column order. Its last column already contains peak-normalized steady-state intensities.

From the repository root, `python examples/run_examples.py` reproduces the single and global lifetime fits. `python examples/run_spectra_example.py` reproduces the independent TRES/TRANES demonstration. Outputs are saved under `example_results/`.

`EXAMPLE_DATA.json` records the relationship between the examples and their checksums. The MIT licence covers the original software and documentation. The Bryopsis source has its own CC BY 4.0 terms. No separate data licence is assigned to the maintainer-supplied fitted table in this package.
