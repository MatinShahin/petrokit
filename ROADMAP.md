# Roadmap

## Released

- 0.1: core PVT, reservoir and drilling methods, pint units, MCP server and Claude skill.
- 0.2: production, well testing and petrophysics modules; API casing ratings, directional surveys, power-law hydraulics and aquifer models.
- 0.3: regional PVT correlations and simulator tables; Carter-Tracy aquifer, LET relative permeability, SWOF and SGOF tables, heterogeneity measures; gas-well BHP, gas lift, ESP sizing, Fetkovich IPR and modified hyperbolic decline; type-curve matching, sealing faults and gas Horner analysis; kill sheet, kick tolerance, surge and swab, torque and drag; Pickett plot and Waxman-Smits saturation.
- 0.4: Hagedorn-Brown, Jones-Blount-Glaze IPR, gas-lift valve spacing and wet-gas gravity; Stiles and Muskat forecasts; closed and dual-porosity well-test models with automatic matching; cuttings transport, Bourgoyne-Young ROP and triaxial stress; dual-water saturation and depth matching.
- 0.5: rate transient analysis (Blasingame, NPI, flowing material balance and linear flow) and well economics (NPV, IRR, payout, cash flow, breakeven price and tornado sensitivity).

## Planned for 0.6

- PVT: McCain oil density, gas solubility in water and Peng-Robinson flash.
- Production: Gray correlation for gas-condensate wells, rod-pump design to API RP 11L, Duns-Ros flow map and type-curve decline analysis.
- Reservoir: Tarner prediction and gas-cap and water-drive forecasts.
- Rate transient analysis: Blasingame and Agarwal-Gardner type-curve matching, gas analysis in pseudo-pressure and pseudo-time, and bilinear and SRV models for unconventional wells.
- Economics: after-tax cash flow with depreciation, royalty regimes and production-sharing contracts; Monte Carlo reserves and NPV.
- Well testing: channel and rectangular boundaries, horizontal and fractured wells, deconvolution and interference tests.
- Drilling: Herschel-Bulkley hydraulics, stiff-string torque and drag, buckling and wellbore stability.
- Petrophysics: Hingle plot, NMR permeability, multimineral solver and facies clustering.

## Later

- `petrokit.workflows`: well screening from logs to rates in a single call.
- Streamlit applications hosted on Hugging Face Spaces.
- Zenodo DOI and a conda-forge package.
