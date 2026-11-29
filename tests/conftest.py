import glob
import os

import pytest

DATA_DIRS = [os.environ.get("VPA_DATA", ""), os.path.expanduser("~/vlbi-data"),
             os.path.expanduser("~/eht-data"), os.path.expanduser("~/Descargas/2024-D02-01-main")]


@pytest.fixture(scope="session")
def real_uvfits():
    for d in DATA_DIRS:
        if d and os.path.isdir(d):
            f = sorted(glob.glob(os.path.join(d, "**", "*SGRA*096_hi_hops*.uvfits"), recursive=True))
            if f:
                return f[0]
    pytest.skip("no hay UVFITS reales disponibles (definir VPA_DATA)")
