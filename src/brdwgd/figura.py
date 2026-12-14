"""Figura rápida de um mapa de brdwgd.mapa() com o contorno da área (requer matplotlib)."""
from __future__ import annotations

import numpy as np
import shapely

from . import areas

CORES = {"pr": "YlGnBu", "ET": "YlOrBr", "Tmax": "RdYlBu_r", "Tmin": "RdYlBu_r",
         "Rs": "magma", "RH": "BrBG", "u2": "PuBu"}


def plotar(da, ax=None, cmap=None, contorno=True, **kw):
    """Desenha o mapa (DataArray 2D de brdwgd.mapa) com barra de cores e contorno do IBGE."""
    import matplotlib.pyplot as plt

    if da.ndim != 2:
        raise ValueError("plotar espera um mapa 2D (use agregacao= ou selecione um dia com .isel(time=0))")
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 6))
    lat, lon = da.lat.values, da.lon.values
    dy, dx = abs(lat[1] - lat[0]) / 2, abs(lon[1] - lon[0]) / 2
    ext = (lon.min() - dx, lon.max() + dx, lat.min() - dy, lat.max() + dy)
    v = da.values if lat[0] > lat[-1] else da.values[::-1]
    im = ax.imshow(v, extent=ext, cmap=cmap or CORES.get(da.attrs.get("variavel"), "viridis"),
                   interpolation="nearest", **kw)
    if contorno:
        a = da.attrs
        A = areas.area(a["area"], None if a["codigo"] == "None" else a["codigo"])
        for g in getattr(shapely.get_parts(A.geometria), "tolist", lambda: [A.geometria])():
            for anel in [g.exterior, *g.interiors]:
                x, y = np.asarray(anel.coords).T
                ax.plot(x, y, color="0.2", lw=0.6)
    a = da.attrs
    plt.colorbar(im, ax=ax, shrink=0.8, label=f"{a.get('variavel')} ({a.get('units')})")
    ax.set_title(f"{a.get('nome_area')} — {a.get('variavel')} {a.get('agregacao')}\n"
                 f"{a.get('inicio')} a {a.get('fim')}", fontsize=10)
    ax.set_xlabel("longitude")
    ax.set_ylabel("latitude")
    ax.set_aspect("equal")
    ax.grid(False)
    return ax
