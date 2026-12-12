# Roadmap

## v0.2 (this release)
Six modules (PVT, reservoir, production, drilling, well testing, petrophysics), 145 functions, MCP server with every function as a tool, Claude skill, six executed notebooks, gallery.

## v0.3: depth where industry users ask first
- **PVT:** Glaso, Petrosky-Farshad, Al-Marhoun; McCain oil density; gas condensate wet-gas gravity; water viscosity, compressibility and gas solubility; black-oil table export (Eclipse PVTO/PVDG).
- **Production:** Hagedorn-Brown and Gray correlations, gas-well VLP (Cullender-Smith), Fetkovich and Jones-Blount-Glaze IPR, gas lift design (unloading valves), ESP and rod-pump sizing, Duns-Ros flow map, decline with terminal decline (modified hyperbolic), type-curve DCA.
- **Reservoir:** Carter-Tracy aquifer, gas-cap and water-drive diagnostic plots (Campbell, Cole), Dykstra-Parsons and Stiles, Corey/LET relative permeability tables (Eclipse SWOF/SGOF export), Schilthuis/Tarner/Muskat predictions.
- **Well testing:** dimensionless type curves with wellbore storage and skin (Stehfest), boundary models (fault, closed), Horner for gas in pseudo-pressure, deconvolution research, interference tests.
- **Drilling:** Herschel-Bulkley hydraulics, surge and swab, cuttings transport and hole cleaning, torque and drag (soft string), kick tolerance, driller's method pressure schedule, Bourgoyne-Young ROP model, biaxial and triaxial casing design.
- **Petrophysics:** Pickett and Hingle plots, Waxman-Smits and dual water, NMR permeability, multi-mineral solver, depth matching.

## v0.4: workflows and apps
- `petrokit.workflows`: full well screening from logs to rates in one call
- Streamlit apps on Hugging Face Spaces
- PyPI release, Zenodo DOI, conda-forge
