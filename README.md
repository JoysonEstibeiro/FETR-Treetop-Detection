## **Treetop Detection from Raster CHM - Testing Established Methods and a New Adaptation of the GTR Algorithm (Diószegi et al., 2024) for Mixed Linear Vegetation**

An R-based project documenting my experiments with individual treetop detection on 1 m resolution CHMs for heterogeneous vegetation along railway corridors, aimed at tree risk assessment and spatial distribution mapping. After testing LM+VWF and GTR, I developed FETR-Only by adapting a discarded part of the GTR algorithm to capture subtle peaks both methods missed. The script outputs both GTR and FETR detections, so users can compare and choose what fits their data.

\---

#### **Why This Project**

Automating tree digitisation along railway lines saves significant time for risk assessment, even if results need some manual refinement. The goal is identifying every tree and shrub above 3 m that could fall across the tracks.

Most CHM-based detection methods are designed for structured forests or well-spaced urban trees. Railway vegetation is a mix of tall broadleaves, conifers, and smaller side shrubs with overlapping canopies and irregular spacing.

Using a 1 m resolution CHM with median smoothing, both LM + VWF and GTR missed smaller side trees. That gap led me to build FETR-Only, isolating a part of GTR's logic that the original discards, to better capture these smaller trees.

\---

#### **Approaches Tested**

**1. LM + VWF - Local Maxima with Variable Window Function (Popescu \& Wynne, 2004):** Detects treetops as height peaks within a size-adaptive search window, larger for taller trees. Works well for dominant, regularly spaced trees but suppresses shorter vegetation sitting near taller neighbours.

**2. GTR - Growing Tree Region (Diószegi et al., 2024):** Slices the CHM top-down and identifies trees where crown patches grow consistently across three consecutive height slices. Better for dominant trees, but the stability check filters out smaller trees that appear briefly before merging into adjacent crowns.

**3. FETR - First Emerging Tree Region Detection:** Built by isolating a part of the GTR logic that the original algorithm discards. When GTR slices the CHM top-down, it identifies newly emerging patches at each slice but throws them away if they don't prove stable across three layers. FETR-Only keeps these first-emergence points as detections, capturing smaller peaks the moment they appear.

||LM + VWF|GTR|FETR-Only|
|-|-|-|-|
|**Strengths**|Simple, fast, effective when tree height and crown size follow a consistent relationship, particularly in single-species or uniform stands|Robust for dominant trees in dense canopy; not dependent on tuning a window threshold|Captures smaller side trees, shrubs, and narrow conifer peaks that other methods miss|
|**Limitations**|Window calibration suppresses shorter trees near taller neighbours; struggles with same-height trees of varying crown sizes|Three-layer stability check filters out subtle peaks at 1 m resolution|Sensitive to CHM noise; open-branched trees (e.g. dying Ash) can produce false peaks even after smoothing|
|**Best suited for**|Regularly spaced, single-layer canopy|Dominant trees in dense, multi-layered forests|Mixed linear vegetation at commonly available 1 m resolution|
|**Reference**|[Popescu \& Wynne, 2004](https://doi.org/10.14358/PERS.70.5.589) / [ForestTools R package](https://github.com/andrew-plowright/ForestTools/blob/master/R/vwf.R)|[Diószegi et al., 2024](https://doi.org/10.1007/s40808-024-02060-w) / [TREETOPS GitHub](https://github.com/DijoG/TREETOPS)|This repository (adapted from GTR)|

\---

#### **How Does the FETR Logic Work?**

FETR is derived from the GTR algorithm's existing slicing machinery. As GTR horizontally slices the CHM top-down, it classifies each newly appearing patch as a "First Emerging Tree Region" and discards it unless it proves stable across three consecutive layers. FETR intercepts these discarded patches and extracts the highest CHM pixel within each one as a treetop. No stability check is required. If a peak emerges, it's captured.

\---

#### **Quick Start**

Requirements: R with packages terra, sf, dplyr, data.table, future, future.apply, crayon, stringr

Steps:

Clone or download this repository
Place your CHM raster (GeoTIFF) in a known location. CHM should be produced from DSM - DTM
Open scripts/FETR_And_GTR_Script.R
Update the user-defined parameters at the top of the script: file paths, CRS, detection thresholds, and dedup distances
Run the script. It sources the two dependency files (TREETOPS_Functions.R and FETR_GTR_Detection.R) automatically
Two GeoJSON files are exported: one for FETR treetops and one for GTR treetops
Load the outputs in QGIS or R to compare which method suits your vegetation

\---

#### **Example 1: Mixed Broadleaf Linear Stretch**

On a mixed broadleaf linear stretch (1 m CHM, 3x3 median filter), FETR detected 75% of visually confirmed trees with zero false positives vs GTR's 50%. The white circles in the 3D point cloud highlight two trees GTR missed because they were smaller peaks next to a dominant neighbour.



[*https://github.com/JoysonEstibeiro/FETR-Treetop-Detection/blob/main/media/broadleaf\_mix\_area.mp4*](https://github.com/JoysonEstibeiro/FETR-Treetop-Detection/blob/main/media/broadleaf_mix_area.mp4)

\---

#### **Example 2: Conifer Plantation**

FETR works particularly well here. Conifer peaks are narrow and often span only 1–2 height slices in the smoothed CHM, making them too brief to pass GTR's three-layer stability check.



[*https://github.com/JoysonEstibeiro/FETR-Treetop-Detection/blob/main/media/conifer\_area\_comparison.mp4*](https://github.com/JoysonEstibeiro/FETR-Treetop-Detection/blob/main/media/conifer_area_comparison.mp4)

\---

#### **Example 3: Tall Open-Branched Trees - FETR False Positives**

Tall open-crowned trees with multiple peaks in a smoothed CHM cause FETR to detect false treetops within a single crown. For example, Ash trees, which are common across Ireland and increasingly affected by dieback, develop open, skeletal branching that creates these false peaks.



[*https://github.com/JoysonEstibeiro/FETR-Treetop-Detection/blob/main/media/tall\_tree\_false\_positives.png*](https://github.com/JoysonEstibeiro/FETR-Treetop-Detection/blob/main/media/tall_tree_false_positives.png)

\---

#### **Limitations and Future Work**

* **Limitation:** A single set of parameters does not work equally well for both conifers and broadleaves. Conifer peaks are narrow and span fewer height slices, while broadleaf crowns are wider and more gradual, so optimal `level\_increment` and `dedup\_distance` values differ between the two.
* **Explore CHM-based methods to differentiate vegetation types:** Using crown shape metrics or treetop detection patterns from FETR and GTR outputs as input data for classifying conifers vs broadleaves without additional imagery.
* **Height-adaptive filtering for false positive reduction:** Implement a variable distance filter tied to tree height to retain only the true dominant peak within open, multi-branched crowns, reducing false detections on trees like dying Ash.

\---

#### **Data**

Example data used in this project:

* Source: [OpenTopography](https://opentopography.org/)
* Dataset: Auckland Part 2, New Zealand 2024
* Licence: CC BY 4.0
* DOI: [10.5069/G9M906V9](https://doi.org/10.5069/G9M906V9)

The raw point cloud was processed in CloudCompare to generate a 1 m resolution CHM (DSM - DTM).

\---

#### **References**

* Popescu, S.C. and Wynne, R.H. (2004) 'Seeing the trees in the forest: using lidar and multispectral data fusion with local filtering and variable window size for estimating tree height', *Photogrammetric Engineering \& Remote Sensing*, 70(5), pp. 589–604.
* Diószegi, G., Molnár, V.É., Nagy, L.A., Enyedi, P., Török, P. and Szabó, S. (2024) 'A new method for individual treetop detection with low-resolution aerial laser scanned data', *Modeling Earth Systems and Environment*, 10(4), pp. 5225–5240.

\---

#### **Acknowledgements**

FETR detection is derived from the GTR algorithm and TREETOPS R package by Diószegi et al. (2024). Pipeline developed with assistance from Claude AI (Anthropic) for code generation and geospatial methodology discussion. All analytical decisions, parameter tuning, and project direction by Joyson Estibeiro.

