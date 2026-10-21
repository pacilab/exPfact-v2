"""
Guards for the private Flet internals the GUI relies on.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

ui/widgets.py:is_live reads page.session.index, and ui/dive/chart.py resets
MatplotlibChart's private __started flag and wraps its _receive_loop. These
are not public API, so a Flet upgrade can remove them silently; these tests
fail first. environment.yml pins flet and flet-charts to the tested version.

Run with:  python -m pytest fletApp/tests -q
"""
import importlib.metadata as metadata
import inspect

from flet.messaging.session import Session
from flet_charts import MatplotlibChart

TESTED = "1.0.3"


def test_pinned_versions():
    assert metadata.version("flet") == TESTED
    assert metadata.version("flet-charts") == TESTED


def test_session_keeps_a_control_index():
    assert isinstance(getattr(Session, "index", None), property)


def test_matplotlib_chart_private_loop():
    src = inspect.getsource(MatplotlibChart)
    assert "__started" in src
    assert hasattr(MatplotlibChart, "_receive_loop")
