# Roadmap

## Done
- **v0.1** core PVT, reservoir, drilling; units; MCP; skill.
- **v0.2** production, well testing and petrophysics modules; casing, surveys, power law, aquifers.
- **v0.5** rate transient analysis (Blasingame, NPI, flowing material balance, linear flow) and well economics (NPV, IRR, payout, cash flow, breakeven, tornado).
- **v0.4** Hagedorn-Brown, JBG IPR, gas-lift valve spacing, wet-gas gravity; Stiles, Muskat; closed and dual-porosity well-test models with matching; cuttings transport, Bourgoyne-Young, triaxial stress; dual water, depth matching.
- **v0.3** regional PVT correlations and simulator tables; Carter-Tracy, LET, SWOF/SGOF, heterogeneity; gas-well BHP, gas lift, ESP, Fetkovich IPR, modified hyperbolic; type-curve matching, faults, gas Horner; kill sheet, kick tolerance, surge/swab, torque and drag; Pickett, Waxman-Smits.

## v0.6: next
- **PVT:** McCain oil density; gas solubility in water; EOS (Peng-Robinson) flash.
- **Production:** Gray correlation for gas-condensate wells, rod-pump design (API RP 11L), Duns-Ros flow map, type-curve DCA.
- **Reservoir:** Tarner prediction, gas-cap and water-drive forecasts.
- **RTA:** Blasingame/Agarwal-Gardner type-curve matching, gas RTA in pseudo-pressure and pseudo-time, unconventional (bilinear and SRV) models.
- **Economics:** after-tax cash flow (depreciation, royalty regimes, production-sharing contracts), Monte Carlo reserves and NPV.
- **Well testing:** channel and rectangular boundaries, horizontal wells, fractured wells, deconvolution, interference tests.
- **Drilling:** Herschel-Bulkley hydraulics, stiff-string torque and drag, buckling, wellbore stability.
- **Petrophysics:** Hingle plot, NMR permeability, multi-mineral solver, facies clustering.

## Later: workflows and apps
- `petrokit.workflows`: full well screening from logs to rates in one call
- Streamlit apps on Hugging Face Spaces
- Zenodo DOI, conda-forge
