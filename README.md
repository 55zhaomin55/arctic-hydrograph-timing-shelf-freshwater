# Beyond Seasonal Discharge Magnitude: Hydrograph Timing and Antecedent Shelf Freshwater in Arctic River–Shelf Systems

MATLAB code and derived data accompanying the manuscript by Min Zhao, Diandian Bai, and Huapeng Qin. This package covers main-text Figures 1–11 and Supplementary Figures S1–S2.

## Render the manuscript figures

Open the repository root in MATLAB and run

```matlab
run_all
```

The scripts load the bundled editable MATLAB figures and export 600 dpi PNG and PDF files under `outputs/`. This workflow uses MATLAB and the contents of this repository. The full workflow was verified in MATLAB R2025b.

## Recompute the figures from source data

See [DATA.md](DATA.md) for the source products, prepared input files, and software setup. With these inputs configured, run `run_preprocessing` to recompute the analyses and generate figures and selected numerical tables under `outputs/processed/`.

| Path | Contents |
| --- | --- |
| `figures/` | Entry points for rendering the bundled figures |
| `preprocessing/` | Source-data computations and plotting scripts |
| `data/processed/` | Editable figure files and selected derived tables for the revised manuscript |
| `data/reference/integrated-timing-state/` | Previous-version CSV inputs for the standalone integrated analysis |

Run `Integrated_Timing_AntecedentState_Analysis` from the repository root to repeat the standalone timing and antecedent-state diagnostic with its archived inputs. See [the data guide](DATA.md#standalone-integrated-analysis) for provenance.

The MATLAB code is released under the [MIT License](LICENSE). Third-party data remain subject to the respective providers’ terms.
