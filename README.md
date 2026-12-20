# visakhapatnam-groundwater-potential-dss
25-Year Visakhapatnam Groundwater Potential Decision-Support Web App (2001–2026) built with Google Earth Engine
# Visakhapatnam 25-Year Groundwater Potential DSS (2001–2026)

An interactive **Google Earth Engine (GEE) Web App** tracking 25 years of dynamic groundwater recharge potential across Visakhapatnam, Andhra Pradesh at 30 m resolution.

**Live Web App:** https://tidy-fort-494905-s0.projects.earthengine.app/view/vizag-gw-25yrs

## Key Features
- **Synced Swipe Comparison:** Compare any two years between `2001` and `2026` side by side.
- **6-Factor Dynamic AHP Model:** Combines static terrain and soil factors with annual land-cover and rainfall drivers.
- **25-Year OLS Linear Trend:** Pixel-wise regression (`ee.Reducer.linearFit`) across all 26 years to separate persistent depletion from single-year monsoon anomalies.
- **Priority Recharge Zones:** Flags flat areas (`< 10°` slope) with declining 25-year trends to highlight candidate rainwater-harvesting and check-dam sites.
- **Live Sensitivity Sliders:** Adjust all 6 AHP weights in real time (auto-normalized to 100%) and recalculate the model.
- **Point Diagnostics:** Click anywhere inside Visakhapatnam for `% change`, decade trend, 6-factor score breakdown, and 25-year CHIRPS rainfall history.

## Datasets Used
| Factor | Dataset | Resolution | Default Weight |
| :--- | :--- | :--- | :--- |
| Terrain Slope | USGS SRTM (`SRTMGL1_003`) | 30 m | 20% |
| Soil Permeability | OpenLandMap Sand Fraction (`b30`) | 250 m | 15% |
| Perviousness (inv. NDBI) | Landsat 5/7/8/9 Collection 2 SR | 30 m | 25% |
| Vegetation (NDVI) | Landsat 5/7/8/9 Collection 2 SR | 30 m | 15% |
| Annual Rainfall | CHIRPS Daily | ~5.5 km | 15% |
| Surface Moisture (MNDWI) | Landsat 5/7/8/9 Collection 2 SR | 30 m | 10% |

## How to Run in GEE Code Editor
1. Open [vizag_groundwater_dss.js](vizag_groundwater_dss.js) and copy the code.
2. Paste it into the [Google Earth Engine Code Editor](https://code.earthengine.google.com/).
3. Replace the `aoi` asset path with your own region of interest (or keep the public Visakhapatnam boundary) and click **Run**.

## Limitations & Future Work
This model estimates **surface recharge potential**, not direct borewell depth. Future iterations will validate the zones against **CGWB observation well records** and integrate GSI lithology/lineament density layers.
## App Screenshots
<img src="images/Screenshot%202026-12-20%20212350.png" width="100%" />
<img src="images/Screenshot%202026-12-20%20212554.png" width="100%" />
<img src="images/Screenshot%202026-12-20%20212748.png" width="100%" />
