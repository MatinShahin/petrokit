"""petrokit: petroleum engineering calculations from the classic textbooks.

Subpackages
-----------
- :mod:`petrokit.pvt`        gas, oil and water properties (McCain; Ahmed)
- :mod:`petrokit.reservoir`  volumetrics, flow, IPR, material balance,
  displacement (Ahmed)
- :mod:`petrokit.production` multiphase flow (Beggs-Brill), VLP, nodal analysis,
  chokes, liquid loading, decline curves, gas-well deliverability
- :mod:`petrokit.drilling`   hydrostatics, well control, rheology and hydraulics,
  bit optimisation, casing design, directional surveys, cementing, pore and
  fracture pressure
- :mod:`petrokit.well_test`  drawdown and buildup analysis, derivative,
  superposition, wellbore storage, gas pseudo-pressure
- :mod:`petrokit.petrophysics` shale volume, porosity, saturation, permeability,
  LAS reading and quick-look interpretation

All functions take oilfield units as plain floats, or pint quantities
(``petrokit.Q_``) that are converted automatically.
"""
from . import drilling, petrophysics, production, pvt, reservoir, well_test
from .units import Q_, ureg

__version__ = "0.4.0"
__all__ = ["pvt", "reservoir", "production", "drilling", "well_test", "petrophysics", "Q_", "ureg",
           "__version__"]
