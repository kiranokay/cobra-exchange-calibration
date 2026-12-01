# COBRA exchange calibration

This local Python app checks whether a metabolic model can explain measurements from a bioprocess. For one sampling interval, it converts analytical and reactor data into specific rates, applies selected rates to the model, and compares a held-out measurement with the resulting feasible range. You can export a fitted SBML model and a JSON record of the inputs, assumptions, and bound changes.

**Validation status.** The app has been benchmarked against measured glucose uptake, oxygen uptake, CO₂ release, and growth in a published *E. coli* chemostat. Glycine secretion by the proposed *serA*-restored, Δ*glyA* Δ*sdaA* strain remains an experimental question. The two cases below show what the available data establish.

The [protocols](PROTOCOLS.md) include an executable benchmark, the glycine capacity comparison, and instructions for validating a measured run.

## Run the app

On macOS with the required packages installed, run `zsh 'Start Calibration.command'` from the project folder. The launcher opens the local app in your browser. Press Control-C in the terminal to stop it.

On another computer, open a terminal in this folder and run the following with Python 3.11–3.13. On Windows, use the equivalent interpreter at `.venv\Scripts\python.exe`.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m streamlit run app.py --server.address 127.0.0.1
```

## Try the example

The example pairs COBRApy’s bundled *E. coli* core network with an explicitly synthetic three-interval run. Select **0 – 1 h**. Glucose and oxygen constrain the model. Acetate is held out. Click **Check model and prepare export**. The fitted biomass objective is about 0.3620 h⁻¹. The acetate observation overlaps the feasible range, which is wide. Download the fitted SBML and its calibration record. The app uses the packages and data on your machine.

## Reproduce the real chemostat benchmark

Sauer and colleagues measured a glucose-limited *E. coli* MG1655 culture at steady state in a 1.0 L chemostat. The dry biomass concentration was 1.45 g/L and the dilution rate was 0.20 h⁻¹. At steady state, the dilution rate gives the observed net specific growth rate. The benchmark uses the glucose-limited row of Table 2. [Sauer et al., 1999, methods and Table 2](https://doi.org/10.1128/JB.181.21.6679-6688.1999)

1. Select **Example model** and **Upload CSV**. Open [sauer1999_chemostat.csv](sauer1999_chemostat.csv).
2. Use the mappings below. Select **Intersect original bounds** and enter zero absolute tolerance to reproduce the calculation at the published central values. The CSV uses 0 and 1 h to encode a representative steady-state hour. The study reports the rates directly. These times are bookkeeping labels.
3. Click **Check model and prepare export**. The interface reports the fitted growth objective and the feasible CO₂ range. Download the SBML to inspect the CO₂ prediction specifically at maximum biomass growth.

| CSV signal | Reaction | Use | Specific rate, mmol/(gDW·h) |
|---|---|---|---:|
| Glucose | `R_EX_glc__D_e` | Constrain | −2.8 |
| Oxygen | `R_EX_o2_e` | Constrain | −8.3 |
| CO2 | `R_EX_co2_e` | Hold out | +8.7 |

### Results

| Quantity | Published observation | Model result | Difference from observation |
|---|---:|---:|---:|
| Growth rate, h⁻¹ | 0.200 | 0.19446 maximum | −2.77% |
| CO₂ release, mmol/(gDW·h) | 8.70 | 8.52481 at maximum growth | −2.01% |
| CO₂ release over all feasible growth rates, mmol/(gDW·h) | 8.70 | 3.280–11.133 | Inside range |

Only glucose and oxygen uptake were imposed. I reloaded the exported SBML and checked the minimum and maximum CO₂ flux at the optimal growth rate. Both equalled 8.52481 to the precision shown. The broad interval in the last row is what the app displays when it checks a held-out signal. These two CO₂ comparisons answer different questions.

The core model slightly underpredicts both observations. With the input rates fixed to their published central values, demanding growth of exactly 0.200 h⁻¹ makes the model infeasible. Reporting both the error and the overlap matters here. The comparison covers one published condition with rounded rates. It does not estimate accuracy across different feeds, strains, or process phases.

## Glycine production through the reductive glycine pathway

**Published production measurement.** Fu and colleagues measured 0.75 mmol/L glycine after 6 h in a whole-cell assay with engineered *E. coli* BL21(DE3), strain E. The reported volumetric productivity is reproduced by dividing 0.75 by 6, giving **0.125 mmol/(L·h)**. The assay began with 10 mmol/L formate. This gives 0.075 mol glycine per mol formate initially supplied. A yield per mol consumed requires residual formate or a measured uptake rate. The authors report wet cell mass for this assay, so a biomass-specific production rate requires a dry-mass measurement or a strain-specific wet-to-dry calibration. [Fu et al., 2026, §§2.8 and 3.5, Fig. 4D](https://doi.org/10.3390/microorganisms14010236)

**Proposed strain.** The project’s separate iJO1366 feasibility test kept *serA* functional at native model capacity, deleted *glyA* and *sdaA*, closed glucose and glycine uptake, and fixed formate uptake at 10 mmol/(gDW·h). The gene rules retain alternative serine deaminase activity after the *sdaA* deletion. With the original glycine-cleavage direction, the theoretical maximum glycine secretion was 0.376 mmol/(gDW·h). Allowing the reverse reaction raised the maximum to 1.317. Zero secretion was feasible in both cases, and both maxima were attained at zero growth. The two bounds came from simulations. The BL21 assay above used a different catalyst and reports a volumetric endpoint, so it cannot verify either bound. The bundled core model lacks the glycine exchange. Use a strain-specific genome-scale SBML model for this question. [iJO1366 glycine cleavage reaction](https://bigg.ucsd.edu/models/iJO1366/reactions/GLYCL)

**Test on a matched run.** Use a model that already encodes the genotype and the justified reaction directions. Supply time-matched dry biomass, broth volume, extracellular glycine and formate, and the quantities added or withdrawn during each interval. Include a measured oxygen uptake rate when available. Set a measured growth band in the supplied SBML if the comparison is for growing cells. In the app, constrain formate uptake and hold out glycine (`R_EX_gly_e` in the tested SBML). Report the observed glycine rate, measurement uncertainty, predicted range, and whether zero remains feasible. An independent run can test transfer across batches. Carbon-label measurements can distinguish production through the reductive pathway from glycine produced by other routes. [Experimental pathway tracing in E. coli](https://pubmed.ncbi.nlm.nih.gov/29763299/)

## Use a run

1. Upload a UTF-8 SBML Level 3 FBC v2 steady-state model with an active linear objective and explicit bounds. Use a model with exchange units of mmol per gram dry biomass per hour. The app uses the model's native reaction IDs and objective. Units are assumed, so convert incompatible model units before use.
2. Upload one UTF-8, comma-separated CSV per run. Use the bundled example as a template. Select a pair of adjacent sample times. Rates describe the interval ending at the later row.
3. Map signals to single-metabolite exchanges, including gases if you have a measured specific gas rate. Mark each as **Constrain**, **Hold out**, or **Ignore**. Set an absolute tolerance in rate units for each active signal. Zero requests an exact rate. Choose tolerances from measurement uncertainty or replicate variability.
4. Review the proposed reaction bounds. Intersection preserves existing limits. Replacement can widen or reverse a mapped exchange, for example when a model medium closes a nutrient that the run actually consumed.
5. Check the fitted model and export the interval-specific SBML file and JSON record. The record includes both endpoint samples, flux conversions, tolerances, bound changes, solver results, and file fingerprints. Repeat for other intervals as needed.

## CSV columns

| Column | Unit and meaning |
|---|---|
| time_h | Elapsed hours, strictly increasing |
| volume_L | Working broth volume, L |
| biomass_gDW_L | Positive dry biomass concentration, gDW/L |
| conc:Name | Dissolved analyte at each sample, mmol/L |
| added:Name | Total mmol of this analyte delivered between samples, including all feeds |
| removed:Name | Total mmol withdrawn between samples, including sampling and harvest |
| rate:Name | Direct interval-average net specific secretion, mmol/(gDW·h). Enter uptake as a negative number. |

Use the same analyte name in each concentration/added/removed trio. Enter zero for absent flows. The first row has no interval, so added, removed, and direct-rate entries there must be blank or zero. A direct-rate signal requires only its rate column. Enter an oxygen rate derived from a gas balance if available. Dissolved oxygen percentage, pH, RPM, and temperature require a separately established process relationship before conversion to exchange bounds.

## Method and interpretation

For two samples with concentration C, volume V and dry biomass concentration X, the estimated integrated biomass exposure is `Δt × (X₀V₀ + X₁V₁)/2` in gDW·h. The signed specific exchange rate is `(C₁V₁ − C₀V₀ − added + removed) / exposure`. The trapezoidal approximation works best when total biomass varies smoothly between samples. Use a shorter interval around a sharp process change. The balance attributes the remaining analyte change to metabolism. Account for noncellular losses such as stripping before interpreting volatile analytes.

For a mapped exchange with stoichiometric coefficient s, net secretion is `−s × reaction flux`. The app converts the measurement band into reaction-direction bounds and solves the original objective with the selected constraints. A held-out signal is compared against the feasible minimum and maximum of that exchange across all objective values. Each held-out signal is tested individually. A broad compatible range provides little predictive evidence. Use an independent run to test whether calibrated assumptions transfer.

Each export represents one interval. Steady-state feasibility and matching the exported objective establish numerical consistency. Experimental accuracy depends on the input model, measured rates, and out-of-sample comparisons.

The source document is cloned. New bound parameters are attached only to mapped reactions so shared parameters elsewhere retain their values. Before offering the download, the app reloads the exported bytes, checks reaction bounds, and solves the original objective again.

COBRApy’s [growth media guide](https://cobrapy.readthedocs.io/en/latest/media.html) describes exchange bounds. Its [model I/O guide](https://cobrapy.readthedocs.io/en/latest/io.html) covers SBML support.
