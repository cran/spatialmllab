# reference_v1

Demo landscape (seed 7) sample table, fold vectors (seed 42), GWR coefficients (adaptive bisquare, 80 neighbours, covariates c1 and c2) and metrics written by `tools/make_reference.py`. `tests/smoke_reference.py` recomputes and compares them; the R package spatialmllab must reproduce them.

Parity files written once by `tools/make_parity.py` (never imported by the plugin): `parity_geostats_gwr.csv` and `parity_geostats_gwr_gaussian.csv` (GeoStats Lab `calculate_gwr`, adaptive bisquare 80 neighbours and fixed Gaussian 1000 m), `parity_geostats_knndm.csv` (GeoStats Lab `spatial_knndm_assignment`, k = 5, random_state 42) and `parity.json` (their AICc and tr(S); spatialcv 0.1.1 empirical variogram, CV nearest-neighbour distances and W per design).
