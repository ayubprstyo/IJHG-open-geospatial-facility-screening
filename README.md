# Open geospatial screening of healthcare facility distribution in Indonesia

Code, derived data and figures for:

> Prasetyo, A. and Amalia, F. (forthcoming), "Using open geospatial data to support healthcare facility distribution governance in Indonesia", *International Journal of Health Governance*, doi: 10.1108/IJHG-08-2026-0190. Accepted 24 December 2026.

The study combines OpenStreetMap-derived health facility records (Humanitarian OpenStreetMap Team), WorldPop 2020 gridded population and geoBoundaries administrative boundaries. It builds six facility-distribution indicators for 34 provinces (ADM1) and 519 districts/cities (ADM2), compares K-Means clusters across the two levels, and benchmarks the open-data layer against Ministry of Health facility counts.

**Important:** the facility layer is an open-data signal, not an official Ministry of Health registry. Low or zero mapped counts indicate where the open layer is incomplete and where official records should be checked. They are not evidence that services are absent.

## Contents

```
notebooks/
  01_original_workflow.ipynb                  Original workflow: download, cleaning, aggregation,
                                                    indicators, K-Means, ARI/NMI, Moran's I (all-touched rule)
  02_data_download.ipynb
                                                    Re-downloads the source data and recomputes WorldPop
                                                    zonal sums with the all-touched and cell-centre rules
scripts/
  r2a.py      Cell-centre population, re-clustering, Moran's I with alternative weights, parent provinces
  r2b.py      Final tables: K = 2-8 indices, descriptives, cluster profiles, perturbation analysis,
              Ministry of Health benchmark, 38-province re-aggregation
  bench.py    Stand-alone benchmark against Ministry of Health counts (original population rule)
  figs.py     Figures 3-6
data/
  input/snapshot_unit_level.xlsx   Unit-level outputs of the original workflow, including the
                                            archived facility counts by unit and category (see "Facility snapshot")
  input/moh_counts_2022.csv        Puskesmas and hospital counts by province, 2022
  intermediate/population_ADM1.csv, population_ADM2.csv
                                            WorldPop 2020 sums per unit, all-touched and cell-centre rules
  intermediate/source_versions.json         Download URLs, dates and boundary versions of the source data
  raw/                                      Empty: place downloaded source files here (see below)
outputs/      Derived tables reported in the article (see "Outputs")
figures/      Figures 3-6 as published
```

## Source data (not redistributed)

| Source | Version used | Where to obtain | Licence |
|---|---|---|---|
| HOT/OSM Indonesia Health Facilities | Original snapshot: 6,828 records (2026); see note below | Humanitarian Data Exchange, `hotosm_idn_health_facilities` | ODbL 1.0, © OpenStreetMap contributors |
| WorldPop Indonesia 2020 population | 1 km, constrained, R2025A (`idn_pop_2020_CN_1km_R2025A_UA_v1.tif`) | data.worldpop.org / hub.worldpop.org | CC BY 4.0 |
| geoBoundaries Indonesia ADM1 / ADM2 | gbOpen, 34 ADM1 and 519 ADM2 units (IDN-ADM1-65028918) | geoboundaries.org | CC BY 4.0 |
| Ministry of Health facility counts | Indonesia Health Profile 2022, annex tables | layanandata.kemkes.go.id | Public statistics |
| Natural Earth countries (map background only) | naturalearth_lowres, as bundled with GeoPandas 0.14 | naturalearthdata.com | Public domain |

To re-run the scripts, run notebook 02 (on Kaggle with Internet enabled, or locally after changing the paths) and place its outputs as follows:

- `raw/geoboundaries_IDN_ADM1.geojson`, `raw/geoboundaries_IDN_ADM2.geojson` → `data/raw/`
- `checks/population_ADM1.csv`, `checks/population_ADM2.csv` → `data/intermediate/` (already included)
- the unzipped current HOT/OSM GeoJSON → `data/raw/hotosm_current/` (used only for the 38-province distance proxy)
- the Natural Earth shapefile → `data/raw/naturalearth/` (figures only)

Then, from the repository root:

```
python scripts/r2a.py
python scripts/r2b.py
python scripts/figs.py
```

## Facility snapshot

The OSM facility layer changes continuously. The current HOT/OSM export differs from the 2026 snapshot used in the article (the export downloaded on 11 October 2026 contained 18,854 features). The individual facility points of the original snapshot were not retained, so the analysis is reproduced from the archived unit-level facility counts in `data/input/snapshot_unit_level.xlsx` (sheet `Unit_level_labels`). These counts, by unit and by category (hospital, primary care, pharmacy), are the inputs to every indicator. Notebook 01 documents how they were produced. Re-running it today will give different counts.

## Outputs

| File | Content | Article |
|---|---|---|
| `A1_final.csv`, `A2_final.csv` | Unit-level indicators, all-touched and cell-centre population, cluster labels (ADM1, ADM2) | Tables V-VII, Figures 3-6 |
| `desc_cc.csv` | Descriptive statistics of the six indicators | Table V |
| `profiles_cc.csv` | Cluster sizes, members and mean indicators | Table VII |
| `bench_cc.csv` | Province-level OSM vs Ministry of Health counts | Table VIII |
| `perturbation_cc.csv` | Facility-count perturbation results (200 replicates) | Table IX |
| `moran_sens.csv` | Moran's I with Queen, kNN (k = 4, 6) and distance-band weights | Tables VI, IX |
| `P38.csv` | 38-province re-aggregation | Table IX |
| `AppendixA_kscan.csv` | Silhouette, Davies-Bouldin and Calinski-Harabasz for K = 2-8 | Appendix Table A1 |
| `adm2_parent.csv` | Parent province and island group of each ADM2 unit | Table VII |
| `final_numbers.json` | All summary values quoted in the text | — |

## Methods notes

- Population: the article uses the cell-centre rule (`rasterstats.zonal_stats(..., all_touched=False)`), which assigns each 1 km cell to one unit. The original workflow used `all_touched=True`, which counts boundary cells in every unit they touch and inflated ADM2 totals (297.0 vs 276.0 million). Both columns are kept in `A1_final.csv` and `A2_final.csv`.
- FPR counts all retained features including pharmacies; HPR and PCR count hospitals and primary-care facilities only. REF_RATIO is set to 0 where no primary-care facility is mapped.
- Clustering: K-Means on standardised indicators, 30 initialisations, `random_state = 42`, K selected by the highest silhouette.
- Moran's I values use 999 permutations; p-values can vary slightly between runs.
- Perturbation: each unit receives its own factor drawn from U(0.9, 1.1), U(0.8, 1.2) or U(0.8, 1.0); NFD_KM is held fixed; seed 2026.

## Known issues

- Figure 6: the facility-concentrated units are drawn with a dark red-brown outline. In small multi-island units such as Kepulauan Aru the outline dominates the fill, so the unit can look like a third category. Only two clusters exist at ADM2. The outline colour is set in `figs.py` (`clmap`, `edgecolor`).
- For the 38-province test, the distance proxy (NFD_KM) of the six Papua-region provinces was computed from the later OSM export; the other provinces keep their original values.

## Software

Python 3.12; pandas 2.2.2; NumPy 2.0.2; GeoPandas 1.1.3; Shapely 2.1.2; rasterio 1.5.0; rasterstats; scikit-learn 1.6.1; SciPy 1.16.3; libpysal and esda (PySAL); Matplotlib 3.10.0. See `requirements.txt`.

## Licences

- Code (`scripts/`, `notebooks/`): MIT Licence (`LICENSE`).
- Derived tables that contain OpenStreetMap-derived facility counts (`data/input/snapshot_unit_level.xlsx`, `outputs/*.csv`, `outputs/final_numbers.json`): Open Database Licence 1.0 (ODbL), as required for derivatives of OpenStreetMap data. © OpenStreetMap contributors.
- Figures and documentation: CC BY 4.0. Map data © OpenStreetMap contributors; population © WorldPop; boundaries © geoBoundaries.

Generative AI (Claude, Anthropic) was used to help write and run parts of the analysis and figure code (scripts r2a.py, r2b.py, bench.py, figs.py and notebook 02). The authors specified the analyses and reviewed the code and outputs.

## Citation

Please cite the article above. Citation metadata for this repository are in `CITATION.cff`.
