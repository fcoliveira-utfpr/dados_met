"""Grade do BR-DWGD e interpolação bilinear para grade fina (suavização dos mapas).

A classe `Bilinear` segue a de bhc_solo.grade (projeto uses_bhc_br): os quatro centros vizinhos
de cada pixel fino entram com os pesos bilineares usuais; centros sem dado recebem peso 0 e os
demais são renormalizados, para a borda (litoral, limite da área) não virar NaN nem puxar o
valor para zero. Como é linear nos valores, agregar no tempo antes ou depois dá o mesmo resultado.
"""
from __future__ import annotations

import numpy as np

from . import config


def coords():
    """(lat, lon) dos centros das células — lat decrescente (norte → sul)."""
    lon = config.X0 + (np.arange(config.LARGURA) + 0.5) * config.DX
    lat = config.Y0 - (np.arange(config.ALTURA) + 0.5) * config.DX
    return np.round(lat, 5), np.round(lon, 5)


def indice(lat, lon):
    """(linha i, coluna j) da célula que contém o ponto; ValueError se fora da grade."""
    j = int(np.floor((lon - config.X0) / config.DX))
    i = int(np.floor((config.Y0 - lat) / config.DX))
    if not (0 <= i < config.ALTURA and 0 <= j < config.LARGURA):
        raise ValueError(f"ponto ({lat}, {lon}) fora da grade do BR-DWGD")
    return i, j


def _posicao(centros, x):
    centros = np.asarray(centros, float)
    o = np.argsort(centros)
    return np.interp(np.asarray(x, float), centros[o], o.astype(float))


class Bilinear:
    """Pesos bilineares de uma grade grossa (lat_c, lon_c) para pixels (lat_f[k], lon_f[k]).

    ok_c: máscara (ny, nx) dos centros com dado. `self(a)` leva (..., ny, nx) → (..., N);
    `self.ok` diz quais pixels têm ao menos um vizinho com dado.
    """

    def __init__(self, lat_c, lon_c, ok_c, lat_f, lon_f):
        ok_c = np.asarray(ok_c, bool)
        ny, nx = ok_c.shape
        fy, fx = _posicao(lat_c, lat_f), _posicao(lon_c, lon_f)
        y0 = np.clip(np.floor(fy).astype(int), 0, ny - 1)
        x0 = np.clip(np.floor(fx).astype(int), 0, nx - 1)
        y1, x1 = np.minimum(y0 + 1, ny - 1), np.minimum(x0 + 1, nx - 1)
        ty, tx = fy - y0, fx - x0
        cantos = ((y0, x0, (1 - ty) * (1 - tx)), (y0, x1, (1 - ty) * tx),
                  (y1, x0, ty * (1 - tx)), (y1, x1, ty * tx))
        self.idx = np.stack([y * nx + x for y, x, _ in cantos])
        w = np.stack([p * ok_c[y, x] for y, x, p in cantos])
        soma = w.sum(0)
        self.ok = soma > 1e-12
        self.w = np.where(self.ok, w / np.where(self.ok, soma, 1.0), 0.0).astype("float32")

    def __call__(self, a):
        a = np.asarray(a)
        plano = a.reshape(a.shape[:-2] + (-1,)).astype("float32", copy=False)
        out = np.zeros(a.shape[:-2] + (self.idx.shape[1],), "float32")
        for k in range(4):
            usa = self.w[k] > 0
            out[..., usa] += self.w[k][usa] * plano[..., self.idx[k][usa]]
        out[..., ~self.ok] = np.nan
        return out
