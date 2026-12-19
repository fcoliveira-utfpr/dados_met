"""Figura de um mapa de brdwgd.mapa() no estilo das figuras de artigo (requer matplotlib).

Estilo das figuras de github.com/fcoliveira-utfpr/mudanca_climatica_br: sem eixos nem título,
barra de cores horizontal abaixo do mapa com rótulo "Variável (unidade)", vírgula decimal,
seta norte e barra de escala no canto, letra do painel "(a)" opcional e contorno do IBGE
(com as divisas das UFs no mapa do Brasil).
"""
from __future__ import annotations

import numpy as np
import shapely

from . import areas

CORES = {"pr": "YlGnBu", "ET": "YlOrRd", "Tmax": "RdYlBu_r", "Tmin": "RdYlBu_r", "Tmed": "RdYlBu_r",
         "Rs": "magma_r", "RH": "BrBG", "u2": "PuBu"}

ROTULOS = {"pr": "Precipitação", "ET": "Evapotranspiração de referência", "Tmax": "Temperatura máxima do ar",
           "Tmin": "Temperatura mínima do ar", "Tmed": "Temperatura média do ar", "Rs": "Radiação solar",
           "RH": "Umidade relativa do ar",
           "u2": "Velocidade do vento a 2 m"}

UNIDADES = {"mm dia-1": "mm/dia", "MJ m-2": "MJ/m²", "MJ m-2 dia-1": "MJ/m²/dia", "m s-1": "m/s",
            "mm década-1": "mm/década", "°C década-1": "°C/década", "% década-1": "%/década",
            "mm dia-1 década-1": "mm/dia/década", "MJ m-2 década-1": "MJ/m²/década",
            "m s-1 década-1": "m/s/década"}

COR_CONTORNO = "#3d3d3d"
COR_DIVISA = "#5f5f5f"
COR_BORDA_BARRA = "#cccccc"
_POS = {"ll": (0.03, 0.04), "lr": (0.74, 0.04), "ul": (0.03, 0.84), "ur": (0.74, 0.84)}


def br(x, casas=None) -> str:
    """Número em português: vírgula decimal e sinal de menos tipográfico."""
    s = f"{x:.{casas}f}" if casas is not None else f"{x:g}"
    return s.replace(".", ",").replace("-", "−")


def _formatador():
    import matplotlib.ticker as mticker
    return mticker.FuncFormatter(lambda x, p: br(round(x, 6)))


def rotulo(da) -> str:
    """'Precipitação (mm)' a partir dos attrs do mapa (ou do nome do DataArray)."""
    a = da.attrs
    v = a.get("variavel", da.name)
    nome = a.get("rotulo") or ROTULOS.get(v) or str(a.get("nome") or v or "").capitalize()
    u = a.get("units")
    return f"{nome} ({UNIDADES.get(u, u)})" if u else nome


def _poligonos(g):
    return [p for p in shapely.get_parts(g) if not p.is_empty]


def _desenhar(ax, geoms, **kw):
    from matplotlib.collections import LineCollection
    linhas = [np.asarray(anel.coords) for g in geoms for p in _poligonos(g)
              for anel in [p.exterior, *p.interiors]]
    ax.add_collection(LineCollection(linhas, **kw))


def _divisas(tipo, codigo, a):
    """Geometrias internas: UFs no mapa do Brasil, municípios no do estado."""
    if tipo == "estados":
        return list(areas._geoms("estados").to_numpy())
    if tipo == "municipios" and a.get("area") == "estado":
        t = areas.tabela("municipios")
        cods = t.loc[t.cod_uf == int(codigo), "cod_ibge"]
        return list(areas._geoms("municipios").reindex(cods).dropna().to_numpy())
    return []


def _passo_bonito(x):
    e = 10 ** np.floor(np.log10(x))
    return min((m * e for m in (1, 2, 2.5, 5, 10)), key=lambda v: abs(v - x))


def _canto_livre(ax, v, ext):
    """Canto ('ll', 'lr', 'ul', 'ur') com menos pixels com dado, para a seta norte e a escala."""
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    ny, nx = v.shape
    ok = np.isfinite(v)
    xs = ext[0] + (np.arange(nx) + 0.5) * (ext[1] - ext[0]) / nx
    ys = ext[3] - (np.arange(ny) + 0.5) * (ext[3] - ext[2]) / ny
    fx = (xs - x0) / (x1 - x0)
    fy = (ys - y0) / (y1 - y0)
    ocup = {}
    for c, (px, py) in _POS.items():
        cx = (fx >= px - 0.03) & (fx <= px + 0.30)
        cy = (fy >= py - 0.03) & (fy <= py + 0.17)
        ocup[c] = ok[np.ix_(cy, cx)].mean() if cx.any() and cy.any() else 0.0
    return min(["ll", "lr", "ul", "ur"], key=lambda c: ocup[c] - 1e-9 * (c == "ll"))


def norte_escala(ax, pos="ll"):
    """Seta norte e barra de escala (4 segmentos alternados, 0 – L/2 – L km) num canto do mapa.

    pos: 'll' (inferior esquerdo), 'lr', 'ul' ou 'ur'. O eixo deve estar em graus (lon, lat).
    O tamanho acompanha o do painel, para ficar igual em figuras com vários mapas.
    """
    from matplotlib.patches import Polygon, Rectangle

    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    w, h = x1 - x0, y1 - y0
    ax.apply_aspect()
    caixa = ax.get_position()
    fig_w, fig_h = ax.figure.get_size_inches()
    larg, alt = caixa.width * fig_w, caixa.height * fig_h       # tamanho do painel, polegadas
    u = 0.045 * max(larg, alt)                                    # unidade de desenho, polegadas
    uy, ux = u / alt * h, u / larg * w                            # unidade em graus de lat e de lon
    fx, fy = _POS[pos]
    bx, by = x0 + fx * w, y0 + fy * h
    km_grau = 111.32 * np.cos(np.radians(by))
    L = _passo_bonito(2.6 * ux * km_grau)                         # comprimento total, em km
    seg = L / 4 / km_grau                                         # segmento, em graus de longitude
    hb = 0.22 * uy
    for k in range(4):
        ax.add_patch(Rectangle((bx + k * seg, by), seg, hb, facecolor="black" if k % 2 == 0 else "white",
                               edgecolor="black", lw=0.6, zorder=9))
    for k, v in [(0, 0), (2, L / 2), (4, L)]:
        ax.text(bx + k * seg, by + 1.8 * hb, br(v), fontsize=7.5, ha="center", va="bottom", zorder=9)
    ax.text(bx + 4 * seg + 0.25 * ux, by + hb / 2, "km", fontsize=7.5, ha="left", va="center", zorder=9)

    # seta norte (desenho de detalhes/north.svg, viewBox 500x500) centrada acima da escala
    ex, ey = uy / 200 * (ux / uy), uy / 200
    nx, ny = bx + 2 * seg, by + 1.3 * uy

    def p(x, y):
        return (nx + (x - 250) * ex, ny + (390 - y) * ey)

    ax.add_patch(Polygon([p(250, 190), p(250, 350), p(145, 390)], closed=True, facecolor="white",
                         edgecolor="black", lw=0.9, joinstyle="miter", zorder=9))
    ax.add_patch(Polygon([p(250, 190), p(355, 390), p(250, 350)], closed=True, facecolor="black",
                         edgecolor="black", lw=0.4, zorder=9))
    ax.text(*p(250, 130), "N", fontsize=9, fontweight="bold", ha="center", va="center", zorder=9)


def letra(ax, txt, x=0.02, y=0.95):
    """Letra do painel, '(a)', em negrito no canto superior esquerdo."""
    txt = txt if txt.startswith("(") else f"({txt})"
    ax.text(x, y, txt, transform=ax.transAxes, fontsize=11, fontweight="bold", ha="left", va="bottom")


def plotar(da, ax=None, cmap=None, contorno=True, divisas="auto", barra=True, escala="auto",
           letra_painel=None, titulo=None, **kw):
    """Desenha o mapa (DataArray 2D de brdwgd.mapa) no estilo de figura de artigo.

    cmap          paleta (padrão: a dos attrs do mapa ou a da variável). Anomalias e tendências
                  usam escala simétrica em torno de zero, a menos que vmin/vmax/norm sejam dados.
    contorno      contorno do IBGE da área.
    divisas       'auto' (UFs no Brasil, nenhuma no estado/município), 'estados', 'municipios' ou None.
    barra         barra de cores horizontal abaixo do mapa, com vírgula decimal.
    escala        canto da seta norte e da barra de escala: 'auto' (o canto mais vazio), 'll', 'lr',
                  'ul', 'ur' ou None.
    letra_painel  'a', 'b', ... → "(a)" no canto superior esquerdo.
    titulo        None (sem título, padrão), True (área, variável e período) ou um texto.
    **kw          vai para imshow (vmin, vmax, norm, ...).
    """
    import matplotlib.pyplot as plt

    if da.ndim != 2:
        raise ValueError("plotar espera um mapa 2D (use agregacao= ou selecione um dia com .isel(time=0))")
    a = da.attrs
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 6.8))
    if da.lat.values[0] < da.lat.values[-1]:
        da = da.isel(lat=slice(None, None, -1))
    ok = np.isfinite(da.values)
    if ok.any():                      # enquadra só onde há dado (ilhas oceânicas sem dado ficam fora)
        li, lj = np.flatnonzero(ok.any(1)), np.flatnonzero(ok.any(0))
        da = da.isel(lat=slice(li[0], li[-1] + 1), lon=slice(lj[0], lj[-1] + 1))
    lat, lon = da.lat.values, da.lon.values
    dy = abs(lat[1] - lat[0]) / 2 if len(lat) > 1 else 0.05
    dx = abs(lon[1] - lon[0]) / 2 if len(lon) > 1 else 0.05
    ext = (lon.min() - dx, lon.max() + dx, lat.min() - dy, lat.max() + dy)
    v = da.values
    if a.get("divergente") and not {"norm", "vmin", "vmax"} & set(kw) and np.isfinite(v).any():
        lim = float(np.nanpercentile(np.abs(v), 98)) or 1.0     # escala simétrica em torno de zero
        kw.update(vmin=-lim, vmax=lim)
    aspecto = 1 / np.cos(np.radians(lat.mean()))   # graus de lon e lat com o mesmo comprimento no centro
    im = ax.imshow(v, extent=ext, cmap=cmap or a.get("cmap") or CORES.get(a.get("variavel"), "viridis"),
                   interpolation="nearest", aspect=aspecto, zorder=1, **kw)

    tem_area = "area" in a and "codigo" in a
    if tem_area and (contorno or divisas):
        codigo = None if a["codigo"] == "None" else a["codigo"]
        if divisas == "auto":
            divisas = "estados" if a["area"] == "brasil" else None
        if divisas:
            fina = divisas == "municipios"
            _desenhar(ax, _divisas(divisas, codigo, a), colors=COR_DIVISA, linewidths=0.15 if fina else 0.35,
                      alpha=0.5 if fina else 0.7, zorder=3)
        if contorno:
            _desenhar(ax, [areas.area(a["area"], codigo).geometria], colors=COR_CONTORNO, linewidths=0.7,
                      zorder=4)

    # margem para a seta norte e a escala não ficarem coladas no mapa
    mx, my = 0.04 * (ext[1] - ext[0]), 0.04 * (ext[3] - ext[2])
    ax.set_xlim(ext[0] - mx, ext[1] + mx)
    ax.set_ylim(ext[2] - my, ext[3] + my)
    ax.set_axis_off()
    if escala:
        norte_escala(ax, _canto_livre(ax, v, ext) if escala == "auto" else escala)
    if letra_painel:
        letra(ax, letra_painel)
    if titulo:
        txt = titulo if isinstance(titulo, str) else (
            f"{a.get('nome_area', '')} — {a.get('inicio', '')} a {a.get('fim', '')}")
        ax.set_title(txt, fontsize=10)
    if barra:
        cb = plt.colorbar(im, ax=ax, orientation="horizontal", shrink=0.6, pad=0.02, aspect=20)
        cb.set_label(rotulo(da), fontsize=11)
        cb.ax.tick_params(labelsize=10, length=4, width=0.8, color="0.15")
        cb.ax.xaxis.set_major_formatter(_formatador())
        cb.outline.set_edgecolor(COR_BORDA_BARRA)
        cb.outline.set_linewidth(1.2)
    return ax
