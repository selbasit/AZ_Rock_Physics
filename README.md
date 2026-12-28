# Azraq K — Unified Multi-Well Rock Physics Framework
**Version 1.0 | first-pass screening | 27 December 2026**

## Purpose
Extend the existing Azraq Final Integrated Fluid Model to include measured elastic properties, deep sandstone characterization, gas chromatography integration, and depth-local test reconciliation. Includes the four-well source data from the existing Library package, executable Python engine, Streamlit interface and real precomputed outputs. No model was trained on DST/MDT outcomes in this run.

## Quick start (Windows / macOS / Linux)
Extract the ZIP, enter the folder, create an environment, then:
```
python -m venv .venv
# Windows: .venv\Scripts\activate
# Linux/macOS: source .venv/bin/activate
python -m pip install -r requirements.txt
python model.py
python plot_results.py
python -m streamlit run app.py
```
The CLI engine and plots were executed against the included data; the Streamlit source was syntax-checked but not browser-tested (Streamlit is not installed in the authoring environment). Results already exist in results/. No internet is required after installing dependencies. Do not distribute proprietary project data outside its authorized team.

## 1. Data and domain
- K-1: SLAM2 and SLAM3, Shows Summary, legacy DST/API and formation pressure records.
- K-2: PEX (includes DTCO and DTSM), Shows Summary and formation tops.
- K-3: SLAM, Shows Summary and formation tops.
- K-5: merged PEX-HRLA-HNGS-DSI-PPC-SP LAS with DTCO/DTSM, Shows Summary, MDT fluid samples and core evidence.
- Primary deep domain: Abu Gabra packages. K-2 and K-3 numbered subdivisions are not automatically equivalent to K-5 SQ-1/SQ-2.
- K-1 preferred Abu Gabra top 795 mKB is from the standardized model tops; legacy evaluation reports 838.8 mKB. Preserve both interpretations and resolve with original picks before structural correlation. All analyses are in MD (mKB), not TVDSS/true vertical thickness. No inferred vertical depth, contacts, reserves or commerciality.

## 2. QC and elastic engine
Mnemonic aliases, missing-value handling, numeric conversion, bounds, duplicate removal; K-1 uses SLAM3 over its valid GR/density/sonic range and SLAM2 outside. Source mnemonic and run are tracked. CRC/curve-level unit reconciliation remains a release gate: CSV CNC assumed PU, NPHI fraction, sonic µs/ft, RHOB g/cc, Rt Ω·m; K-5 LAS confirms sonic/density/neutron units. CSV units are consistent with values, but original headers should be checked.
- Flag washout if CALI−BIT > 1 in and density correction if abs(DRHO)>0.2 g/cc. Flagged samples are excluded from dependent elastic/petro properties; missing QC curves are retained but labeled Incomplete. In particular K-2 lacks a mapped bit size, so absence of washout flag does not guarantee good hole.
- Vp(km/s) = 304.8 / DTP(µs/ft); Vs = 304.8 / DTSM. Vs is measured only and QC-screened for Vp/Vs 1.18–3.5. No inferred shear for K-1 or K-3. Check original DSI/sonic coherence and cycle skips before seismic use.
- AI = RHOB × Vp (MRayl); SI = RHOB × Vs.
- Dynamic shear modulus μ = ρVs²; Ksat = ρ(Vp²−4Vs²/3), GPa with g/cc and km/s.
- λρ = ρ²(Vp²−2Vs²); μρ = (ρVs)²; Poisson = ((Vp/Vs)²−2)/(2((Vp/Vs)²−1)). Dynamic properties are not static geomechanical moduli. No calibrated stress or permeability model.

## 3. Petrophysical baseline
Default GR endpoints use 10th and 90th percentiles of each well's QC-screened Abu Gabra GR; linear Vsh is clipped to [0,1]. Use field- or facies-calibrated GR endpoints for rigorous cross-well comparisons; the auto endpoints are not a mineral-volume solution. Manual common endpoints are available in the interface.
Density porosity uses quartz matrix 2.65 g/cc and screening pore fluid 1.05; PHIT is the density-neutron average; PHIE = PHIT × (1−Vsh). This simplified model can be biased by clay-bound water, gas, mineralogy and invasion. It must not be interpreted as calibrated effective porosity.
Archie Sw = [a Rw/(Rt PHIE^m)]^(1/n), default a=1, m=n=2, Rw=0.08 Ω·m; sensitivity cases 0.05 and 0.15. Candidate screen: Vsh ≤0.40, PHIE ≥0.08, Sw≤0.60, Rt≥10 Ω·m. These are inherited provisional cutoffs, not a fitted reservoir model. The legacy integrated model includes alternative shaly-sand equations; this release implements **Archie baseline only**. A calibrated Simandoux/Indonesian or Dual Water model is required where shale conductivity matters.
- Rw must be obtained from water samples/temperature, Pickett plots on independently water-bearing sands and saturation-model calibration, by formation and compartment. Example temperature correction approximation in °F: Rw(Tf)=Rw(Tref)*(Tref+6.77)/(Tf+6.77); use actual formation temperature and appropriate brine chemistry. No field-temperature correction performed without verified inputs. K-1 legacy Abu Gabra apparent salinities span 3,000–75,000 ppm Cl equivalent, underscoring the uncertainty of one Rw.
- Thickness: midpoint support cells, clipped to formation boundaries; large gaps excluded. No duplicate-depth inflation. HC-screen thickness divided by logged MD thickness is not geological net/gross. The QC-valid thickness is separately reported.

## 4. Mud-gas integration
Preserve recorded shows as intervals in MD. Match only within reported FROM–TO, with overlapping examples resolved using highest TG and flagged by match count. No depth lag shift is applied; review original lag correction, mud system, gas trap, ROP, circulation and contamination. TG measures show magnitude (default ≥1,000 ppm). C1–C5 composition is independent of TG. Sum iso+normal butanes and pentanes; calculate wetness=100(C2+C3+C4+C5)/ΣC, balance=(C1+C2)/(C3+C4+C5), character=(C4+C5)/C3, C1/C2. Undefined ratios remain missing. Haworth-style classes are screening heuristics, not fluid labels. Fluorescence text is retained for manual review, not automatically scored. Gas classes are independent from Archie and cannot predict water; gas-rich response can occur in water-bearing intervals or from residual/migrated hydrocarbons. Heavy oil cannot be identified from gas ratios or impedance alone.

## 5. Fluid-test reconciliation and validation gates
Historical DST intervals are matched within their bounds; MDT point samples use the closest logged sample within ±0.30 m. Samples with incomplete necessary logs are not evaluated. For each matched test the candidate fraction among valid petrophysical samples, modal significant gas screen, elastic medians and observed fluid are separately exported. The fraction is sample-based, not a probability, volumetric saturation or measured interval productivity.
No influx is NOT equivalent to water. Mud-gas and log evidence are independent calculation streams but historical tests were accessible in the previous project, so the comparison is a reconciliation, not blind independent validation. Keep observed fluid above screens at the matched point/test interval, not across whole formations.
- K-1 oil: DST#3 1670–1680 m, 35.4° API; DST#2 2116–2120 m, 29.86° API.
- K-1 gas: DST#1c 2269–2275; DST#1a 2298–2302 m. Condensate/gas: DST#1 2310–2313 m, 62.07° API.
- K-1 pressure water controls 1750–1760 and 1880–1900 m (historical pressure gradient interpretation, not independently sampled water labels).
- K-5 MDT sample 3 2253.5 m: 95% formation water with trace oil; sample 2 2394 m: 100% formation water; sample 1 2516.5 m: 97% formation water with rare oil. Percentages describe recovered sample composition, not in-situ saturation. First-pass positive log-screen at 2253.5 m conflicts with water-dominant sample, while 2394 and 2516.5 m are non-HC-screened. Both latter depths retain an oil-prone gas screen, illustrating why mud gas is not confirmation. Inspect relative depth matching, invasion, sample quality, mobility, shale conductivity and Rw.
- K-5 core reference: SQ-1 1607.5–1625.5 m (88.11% recovery), SQ-2 2233–2239.5 m (95%); lithology and core QC, not a fluid label or fluid-modulus measurement.
Future independent validation: obtain newly acquired samples or pre-register held-out test intervals/wells before tuning, freeze equations and parameters, then report test-level precision/recall, coverage/abstentions and uncertainty (not sample-random split). If tests were used for Rw/cutoff selection, call that calibration. K-2/K-3 currently lack verified direct fluid anchors in supplied package. Do not use gas class as truth or label for training.

## 6. Gassmann and seismic readiness
Editable fixed-frame scenarios use homogeneous fluid mixing (Wood harmonic average), Gassmann saturated bulk modulus, fixed dry shear modulus and volumetric density mixing. Default phi .20, Kmin 37, Kdry 8, mu 8 GPa; brine K 2.5 GPa rho 1.05 g/cc; oil K 1 GPa rho 0.8; gas K .08 GPa rho .2; HC saturation .8. All values hypothetical. These are not Azraq-calibrated fluid properties. Oil viscosity, frequency effects, patchy saturation, stress, anisotropy and mineral mixtures may invalidate simple predictions. Changing porosity without updating frame is sensitivity only.
Next calibration: derive mineral properties from XRD/core; use measured P/T/PVT; fit dry-frame porosity/pressure relationships on vetted brine sands or invert Gassmann with known fluid and reliable elastic logs. Test against held-out measured layers. Validate against checkshots/VSP and wavelet before synthetic seismogram, AVO, or elastic inversion. This release does not generate seismic inversion or predicted shear.

## 7. Outputs
- results/coverage_qc.csv: sample counts/valid sonic coverage.
- results/formation_summary.csv: formation-specific logged and screened MD thickness, Rw sensitivity and elastic medians (sample medians, not thickness-weighted).
- results/Azraq_K-*_interpreted.csv.gz: depth-level interpreted and source curves (open using pandas or decompress for Excel).
- results/mud_gas_screen.csv: recalculated gas ratios and fluorescence.
- results/test_reconciliation.csv: historic observation vs screen, no silent override.
- results/field_rock_physics.png and test_reconciliation.png: real-data plots.
- results/illustrative_gassmann.csv: explicitly hypothetical model.

## Source provenance
Input files copied from your saved Azraq_Final_Integrated_Fluid_Model.zip (November 2026), retaining unchanged names. Additional interpretation context reviewed: Azraq Integrated Fluid Model _Final(1).pptx; AZRAQ K-1_NOD_ Petrophysical Evaluation.doc; Azraq_Integrated_Fluid_Model_v3_1_K5_Comprehensive_Presentation_Illustrated_FIXED.pptx; Azraq_4well_show_summary.csv; Azraq K-5 Pressure Plot Summary.xlsx. The K-5 standalone MDT sampling spreadsheet was not readable through text extraction; the prior model's packaged MDT fluid evidence is used instead. Original data/units, survey and pressure/sample fidelity must be reviewed for final reservoir evaluation.
