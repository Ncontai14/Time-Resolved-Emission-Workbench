"""Reproduce the bundled Bryopsis and synthetic global fits.

Run from the project folder: python examples/run_examples.py
"""
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np
from tcspc import FitConfig, fit_decay, fit_global
from tcspc.io import load_decay, load_tres


def main():
    examples = ROOT / "examples"
    bryopsis = examples / "bryopsis"
    out = ROOT / "example_results"
    bryopsis_config = FitConfig(n_components=3, initial_lifetimes=(0.15, 0.9, 3.5),
                                irf_background=0.32653061224489793,
                                irf_start=0.16, irf_end=1.5,
                                fit_shift=True, shift_bounds=(-0.08, 0.08))
    data = load_decay(bryopsis / "bryopsis_single_680nm.csv")
    irf = load_decay(bryopsis / "bryopsis_irf.csv")
    single = fit_decay(data.time_ns, data.counts, irf=irf.counts,
                       irf_time=irf.time_ns, config=bryopsis_config)
    single.export(out / "bryopsis_single_680nm")
    summaries = {"bryopsis_single_680nm": single.lifetimes.tolist()}
    for label, data_name, irf_name, config in [
        ("synthetic_global", "synthetic_TRES.csv", "synthetic_IRF.csv",
         FitConfig(n_components=2, initial_lifetimes=(0.7, 3.3))),
        ("bryopsis_global", "bryopsis/bryopsis_global.csv", "bryopsis/bryopsis_irf.csv",
         bryopsis_config),
    ]:
        data = load_tres(examples / data_name)
        irf = load_decay(examples / irf_name)
        result = fit_global(data.time_ns, data.counts, irf=irf.counts,
                            irf_time=irf.time_ns, config=config)
        result.export(out / label)
        np.savetxt(out / label / "wavelengths.csv",
                   np.column_stack([np.arange(1, len(data.wavelengths)+1), data.wavelengths]),
                   delimiter=",", header="trace,wavelength_nm", comments="", fmt="%g")
        (out / label / "import_metadata.json").write_text(
            json.dumps({"decay_time_axis": data.metadata,
                        "irf_time_axis": irf.metadata}, indent=2)+"\n")
        summaries[label] = result.lifetimes.tolist()
    print(json.dumps(summaries, indent=2))


if __name__ == "__main__":
    main()
