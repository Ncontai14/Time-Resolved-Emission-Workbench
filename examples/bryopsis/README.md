# Bryopsis LHCII lifetime-fitting example

These time-correlated single-photon counting (TCSPC) measurements are from purified light-harvesting complex II (LHCII) of the alga *Bryopsis corticulans*. The files use comma-separated text and a time axis in nanoseconds. The sampling interval is 0.004 ns (4 ps). Each file has 2,104 time bins.

| File | Workbench use |
| --- | --- |
| `bryopsis_single_680nm.csv` | **Single decay**. Photon counts at 680 nm, selected from the global matrix. |
| `bryopsis_global.csv` | **Global TRES → Upload ASCII data**. Time followed by 11 photon-count traces from 664 through 744 nm at 8 nm intervals. Wavelengths are in the header. |
| `bryopsis_irf.csv` | Measured instrument response function (IRF) for either example. |
| `PROVENANCE.json` | Data citation, author-reported global lifetimes, conversion details and file checksums. |

## Run the fit in the Workbench

1. Open **Single decay** and select **Upload ASCII data** for the 680 nm example, or open **Global TRES → Upload ASCII data** for all 11 wavelengths. Upload the corresponding decay CSV and use `bryopsis_irf.csv` as the measured IRF. Select **ns**. For a global fit, leave the wavelength field blank to use the header.
2. Select **IRF reconvolution** and **Poisson likelihood (raw counts)**. Set **Exponential components** to `3` and enter initial lifetimes of `0.15, 0.9, 3.5` ns. Use the full decay range and leave the decay background free to fit.
3. Expand **Background, shift, and excitation**. In **Subtract IRF background (IRF units)**, enter `0.32653061224489793` counts/bin, the mean of the recorded IRF signal at times below `0.2` ns. Enable **Limit IRF pulse range**, then enter `0.16` and `1.5` ns as the first and last included IRF pulse times. Enable **Fit one shared IRF shift**, then set the lower and upper shift bounds to `-0.08` and `0.08` ns. Leave repetition-period correction off. Use three starts with seed `0`.
4. Run the fit and inspect the residuals. The 680 nm single fit gives approximately `0.103`, `0.996`, and `4.471` ns. The shared lifetimes from the global fit are approximately `0.105`, `1.139`, and `4.484` ns with these settings. The authors' deposited global fit reported `0.120`, `1.217`, and `4.483` ns. The Workbench and the authors' fit can differ in their treatment of the instrument response and fitting settings.

The global fit demonstrates shared lifetime estimation. Steady-state-scaled TRES/TRANES reproduction requires a corresponding emission spectrum. The published deposit contains the TCSPC histograms, IRF and fit results. The article's steady-state spectrum at 475 nm excitation comes from a different excitation condition than the 633 nm TCSPC acquisition. Use the separate maintainer-supplied `examples/fitted_three_components.csv` to try TRES/TRANES reconstruction.

## Data attribution

Lambrev, Petar H. (2021). *Data for: Spectral tuning of light-harvesting complex II in the siphonous alga Bryopsis corticulans and its effect on energy transfer dynamics (Time-resolved fluorescence)*. Mendeley Data, V1. [Dataset](https://doi.org/10.17632/z57sv28ndg.1) · [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/)

Akhtar et al. (2020). *Spectral tuning of light-harvesting complex II in the siphonous alga Bryopsis corticulans and its effect on energy transfer dynamics*. Biochimica et Biophysica Acta (BBA) – Bioenergetics, 1861(7), 148191. [Article](https://doi.org/10.1016/j.bbabio.2020.148191)

The Workbench CSVs relabel the supplied ASCII exports to identify time units and select one wavelength for the single example. Photon counts in the supplied export match the deposited MATLAB arrays exactly. The decimal time strings preserve the export's precision. The data were neither rebinned nor normalized. Keep this attribution with redistributed copies or adaptations.
