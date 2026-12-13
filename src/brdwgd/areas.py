"""Municípios e estados (Malha Municipal IBGE 2024) e suas células na grade do BR-DWGD."""
from __future__ import annotations

import unicodedata
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import pandas as pd
import shapely

from . import config, download


def _ler(nome: str) -> pd.DataFrame:
    return pd.read_parquet(download.arquivo(config.TAG_AUX, nome, verboso=False))


@lru_cache(maxsize=None)
def tabela(nivel: str) -> pd.DataFrame:
    """Tabela de atributos: nivel = 'municipios' ou 'estados'."""
    return _ler(f"{nivel}.parquet")


@lru_cache(maxsize=None)
def _celulas(nivel: str) -> pd.DataFrame:
    return _ler(f"{nivel}_celulas.parquet")


@lru_cache(maxsize=None)
def _geoms(nivel: str) -> pd.Series:
    g = _ler(f"{nivel}_geom.parquet")
    chave = g.columns[0]
    return pd.Series(shapely.from_wkb(g["wkb"].to_numpy()), index=g[chave].to_numpy())


@lru_cache(maxsize=1)
def _brasil():
    """União das UFs sem as frestas entre divisas simplificadas (fecha e reabre 0,01°, sem furos)."""
    u = shapely.union_all(shapely.buffer(_geoms("estados").to_numpy(), 0.01)).buffer(-0.01)
    partes = [shapely.Polygon(p.exterior) for p in shapely.get_parts(u) if p.area > 1e-4]
    return shapely.MultiPolygon(partes)


@lru_cache(maxsize=1)
def mascara_validos() -> np.ndarray:
    import xarray as xr
    with xr.open_dataset(download.arquivo(config.TAG_AUX, "grade.nc", verboso=False),
                         engine="h5netcdf") as g:
        return g.mascara.values.astype(bool)


def _norm(s: str) -> str:
    s = unicodedata.normalize("NFKD", str(s)).encode("ascii", "ignore").decode()
    return " ".join(s.lower().replace("-", " ").replace("'", " ").split())


def municipios(uf: str | None = None) -> pd.DataFrame:
    """Lista de municípios (código IBGE, nome, UF, área, nº de células), opcionalmente de uma UF."""
    t = tabela("municipios")[["cod_ibge", "nome", "uf", "cod_uf", "area_km2", "n_celulas"]]
    return t[t.uf == uf.upper()].reset_index(drop=True) if uf else t


def estados() -> pd.DataFrame:
    return tabela("estados")[["cod_uf", "nome", "uf", "area_km2", "n_celulas"]]


@dataclass
class Area:
    """Área de recorte: geometria, células (i, j, peso) e limites."""
    tipo: str          # 'municipio', 'estado' ou 'brasil'
    codigo: int | None
    nome: str
    geometria: object  # shapely (simplificada, tolerância 0,005°)
    i: np.ndarray
    j: np.ndarray
    frac: np.ndarray   # fração de cada célula dentro da área
    bbox: tuple        # lon_min, lat_min, lon_max, lat_max


def area(tipo: str = "brasil", codigo=None, uf: str | None = None) -> Area:
    """Resolve a área de recorte.

    municipio: codigo = código IBGE de 7 dígitos (int/str) ou nome (com `uf` se houver homônimos).
    estado:    codigo = sigla ('PR'), código IBGE da UF (41) ou nome ('Paraná').
    brasil:    sem código.
    """
    tipo = _norm(tipo).replace(" ", "")
    tipo = {"municipio": "municipio", "mun": "municipio", "estado": "estado", "uf": "estado",
            "brasil": "brasil", "br": "brasil"}.get(tipo)
    if tipo is None:
        raise ValueError("area deve ser 'municipio', 'estado' ou 'brasil'")
    if tipo == "brasil":
        geom = _brasil()
        validos = mascara_validos()
        i, j = np.nonzero(validos)
        return Area("brasil", None, "Brasil", geom, i, j, np.ones(len(i), "float32"),
                    tuple(shapely.bounds(geom)))

    nivel = "municipios" if tipo == "municipio" else "estados"
    chave = "cod_ibge" if tipo == "municipio" else "cod_uf"
    t = tabela(nivel)
    if codigo is None:
        raise ValueError(f"informe o código ou nome do {tipo}")
    if str(codigo).strip().isdigit():
        linha = t[t[chave] == int(codigo)]
    elif tipo == "estado" and len(str(codigo).strip()) == 2:
        linha = t[t.uf == str(codigo).strip().upper()]
    else:
        linha = t[t.nome.map(_norm) == _norm(codigo)]
        if uf:
            linha = linha[linha.uf == uf.upper()]
    if linha.empty:
        raise ValueError(f"{tipo} não encontrado: {codigo!r}")
    if len(linha) > 1:
        ops = ", ".join(f"{r.nome}/{r.uf} ({r[chave]})" for _, r in linha.iterrows())
        raise ValueError(f"nome ambíguo; informe uf= ou o código: {ops}")
    r = linha.iloc[0]
    cel = _celulas(nivel)
    cel = cel[(cel[chave] == r[chave]) & cel.valido]
    if cel.empty:
        raise ValueError(f"{r['nome']} não tem nenhuma célula com dado no BR-DWGD")
    frac = np.where(cel.vizinho, 1.0, cel.frac_celula).astype("float32")
    return Area(tipo, int(r[chave]), f"{r['nome']}" + (f"/{r['uf']}" if tipo == "municipio" else ""),
                _geoms(nivel)[r[chave]], cel.i.to_numpy(), cel.j.to_numpy(), frac,
                (r.lon_min, r.lat_min, r.lon_max, r.lat_max))
