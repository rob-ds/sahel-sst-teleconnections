"""sahelsst — SST-forced teleconnections to Sahel rainfall.

Python port (and methodological upgrade) of the original MATLAB code. See
``docs/methodology_decisions.md`` for the documented divergences from MATLAB.
"""

__version__ = "1.0.0"

from .systems import DISPLAY_NAMES, TABLE1_ORDER, display_name, order_systems  # noqa: E402,F401
