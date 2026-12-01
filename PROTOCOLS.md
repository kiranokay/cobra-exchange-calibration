# Calibration and validation protocols

Use the first protocol to reproduce the published chemostat benchmark, the second to reproduce the glycine capacity calculation, and the third to test a measured run. Exchange rates below use mmol per gram of dry biomass per hour. Negative rates denote uptake.

## 1. Reproduce the chemostat benchmark

1. Install the packages and start the app as described in the [README](README.md).
2. Select **Example model** and upload [sauer1999_chemostat.csv](sauer1999_chemostat.csv). The steady-state glucose-limited culture used 1.0 L broth at 1.45 g dry biomass/L. The two time labels encode one representative hour of the reported steady state.
3. Set glucose (`R_EX_glc__D_e`, −2.8) and oxygen (`R_EX_o2_e`, −8.3) to **Constrain**. Set CO₂ (`R_EX_co2_e`, +8.7) to **Hold out**. Use zero tolerance and **Intersect original bounds** to reproduce the published central-value comparison.
4. Run **Check model and prepare export**. Record the fitted growth objective, CO₂ interval, and both downloads. For this benchmark the fitted maximum growth is 0.19446 h⁻¹ versus 0.200 h⁻¹ observed. The feasible CO₂ range is 3.280–11.133. At maximum growth it narrows to 8.52481.
5. From the project directory, run `python verify_protocols.py` with the project environment active. The check reloads the exported model in memory and computes the CO₂ range both with and without the maximum-growth condition. A value outside the recorded numerical tolerances raises an error.

The measured values are from the glucose-limited row of Table 2. The measured growth rate exceeds the maximum supported by the exact exchange constraints. Preserve that discrepancy in reports. [Sauer et al., 1999](https://doi.org/10.1128/JB.181.21.6679-6688.1999)

## 2. Reproduce the modeled glycine capacity

1. Run `python verify_protocols.py`. The calculation loads the iJO1366 K-12 model distributed with COBRApy 0.30.0.
2. Check the modeled genotype. Functional *serA* (b2913) represents reintroduction at native capacity. The script applies gene-rule knockouts for *glyA* (b2551) and *sdaA* (b1814). Other genes in the serine deaminase rule can retain activity.
3. The two cases fix formate uptake at 10 and close glucose, glycine and cobalamin uptake. Other iJO1366 exchange bounds, including oxygen and CO₂, use bundled defaults. Both cases allow zero growth. The second case allows the glycine cleavage reaction to run in the reductive direction.
4. Compare the minimum and maximum net glycine secretion. Expect 0–0.376 with the original direction and 0–1.317 with reverse flux enabled. These describe feasible capacities under assumed conditions. For a growing process, repeat with its observed growth band and measured substrate uptake in the supplied model.

Extracellular glycine can arise from other reactions. A genotype-matched run can test production rate. Assigning carbon flow specifically to the reductive pathway also requires route-sensitive evidence, such as isotope tracing. [iJO1366 glycine cleavage reaction](https://bigg.ucsd.edu/models/iJO1366/reactions/GLYCL) · [Experimental pathway tracing](https://pubmed.ncbi.nlm.nih.gov/29763299/)

## 3. Validate a measured glycine run

| Record at each sampling time | How to use it |
|---|---|
| Run ID, strain identity, elapsed time and sample ID | Link reactor records, assay results and the model version. |
| Working volume and dry biomass concentration | Calculate the amount of dry biomass in the vessel. Document any OD-to-dry-weight conversion. |
| Extracellular formate and glycine in mmol/L | Estimate formate uptake and glycine secretion between samples. Retain assay calibration, replicate results and quantification limits. |
| Delivered and withdrawn material | Enter the total mmol of each analyte added or removed during each interval. Count feed, harvest and sample draws. |
| Growth estimate and gas balance, when available | Encode the measured growth band in the input SBML and use an independently derived specific oxygen uptake rate as an additional constraint. |

1. Reserve a run for validation before adjusting model bounds or choosing tolerances. Record the intended endpoint, analytical uncertainty and acceptable prediction error.
2. Prepare one CSV per run using the [column definitions](README.md#csv-columns). Enter the material added or withdrawn on the row ending the interval. Mark values below quantification according to the assay and use a defensible interval or omit the signal. Treating such values as exact zeros can create spurious conflicts.
3. Upload the genotype-matched SBML. Constrain formate uptake, hold out glycine secretion, and check every exchange direction in the preview. Start with intersection. Document any bound replacement and its physical basis.
4. Run the fit and export the SBML and JSON. For each interval report the measured glycine rate and uncertainty, the full feasible range, whether they overlap, and whether zero secretion is feasible. Report a point error only if a prediction rule was specified before looking at the held-out observation.
5. If the fit fails, first compare timestamps, concentration units, dry biomass, exchange mapping, and flow corrections against the original records. Record each subsequent model change. Use a separate run to assess a revised model.

Fu et al. report 0.75 mmol/L glycine at 6 h in a BL21(DE3) whole-cell assay, equivalent to 0.125 mmol/(L·h) on their reporting basis. Their wet biomass and distinct strain make this a volumetric comparison only. The article describes its assay and chromatographic measurement in §§2.8 and 2.10. [Fu et al., 2026](https://doi.org/10.3390/microorganisms14010236)
