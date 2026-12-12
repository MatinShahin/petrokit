"""petrokit: petroleum engineering calculations from the classic textbooks.

Subpackages
-----------
- :mod:`petrokit.pvt`        gas, oil and water properties (McCain; Ahmed)
- :mod:`petrokit.reservoir`  volumetrics, flow, IPR, material balance,
  displacement (Ahmed)
- :mod:`petrokit.drilling`   hydrostatics, well control, hydraulics, pore and
  fracture pressure (Bourgoyne et al.)

All functions take oilfield units as plain floats, or pint quantities
(``petrokit.Q_``) that are converted automatically.
"""
from . import drilling, pvt, reservoir
from .units import Q_, ureg

__version__ = "0.1.0"
__all__ = ["pvt", "reservoir", "drilling", "Q_", "ureg", "__version__"]
