"""Índices de extremos a partir dos dados diários, num ponto ou em mapa.

    dias_sem_chuva     dias com pr < limiar (padrão 1 mm)
    chuva_persistente  dias em janelas de 3 dias consecutivos com soma ≥ 60 mm (MapBiomas Atmosfera)
    ondas_calor        dias com Tmax > percentil 90 do dia do calendário (1991–2020, janela de
                       5 dias) em sequências de ≥ 6 dias (WSDI do ETCCDI)
    ondas_frio         o mesmo com Tmin < percentil 10 (CSDI do ETCCDI)
    indices            índices do ETCCDI (PRCPTOT, SDII, R10mm, R20mm, Rx1day, Rx5day, CDD, CWD,
                       TXx, TXn, TNx, TNn, SU, TR, FD, DTR) e R1mm
    dias_limiar        nº de dias em que uma variável passa de um limiar (p. ex. Tmin ≤ 3 °C)

O local é lat=, lon= (ponto → pandas) ou area=, codigo=, uf= (mapa → xarray), como em clima.py.

escala=None (padrão, exceto em indices) dá um único valor para o período [inicio, fim]; 'mensal',
'anual' etc. dão um valor por período. Sequências e somas móveis usam também os dias logo antes
e depois do período pedido (margem), para não cortar um evento na borda.

De onde vêm os dados do mapa: os arquivos anuais (bons para períodos curtos em áreas grandes) ou os
tiles de 2°×2° com a série 1961–2025 (bons para períodos longos ou áreas pequenas). A biblioteca
escolhe a opção com menos dados a baixar. Ver README, seção "Extremos".
"""
from __future__ import annotations

import warnings
from functools import lru_cache

import numpy as np
import pandas as pd
import xarray as xr

from . import api, areas, config, download, escala as esc
from .clima import _onde, _ref

MARGEM_ONDA = 60       # dias lidos antes/depois do período para fechar as sequências de onda
LIMITE_MEMORIA = 1.5e9  # bytes de dados diários na memória para ler pelos arquivos anuais


# ----------------------------------------------------------------------------- períodos
def _segmentos(datas, escala, incompletos, t0):
    """Tabela dos períodos dos dias `datas` (só os do período pedido) e índices de corte."""
    if escala is None:
        n = len(datas)
        tab = pd.DataFrame({"ano": [t0.year], "periodo": [1], "inicio": [t0], "n_dias": [n], "n_obs": [n]})
        return tab, np.array([0]), np.array([True])
    tab = esc.periodos(datas, escala)
    chave = tab["inicio"].values
    corte = np.r_[0, np.flatnonzero(chave[1:] != chave[:-1]) + 1]
    n_obs = np.diff(np.r_[corte, len(chave)])
    tab = tab.iloc[corte].reset_index(drop=True).assign(n_obs=n_obs)
    manter = np.ones(len(tab), bool) if incompletos else (tab["n_obs"] == tab["n_dias"]).values
    return tab, corte, manter


def _reduz(y, corte, op):
    y = np.asarray(y, "float64")
    if op == "soma":
        return np.add.reduceat(y, corte, axis=0)
    if op == "max":
        return np.fmax.reduceat(y, corte, axis=0)
    if op == "min":
        return np.fmin.reduceat(y, corte, axis=0)
    raise ValueError(op)


def _corridas(b, inicios=None):
    """Comprimento da sequência de True que termina em cada dia (eixo 0), reiniciando em `inicios`."""
    t = b.shape[0]
    idx = np.arange(t).reshape((-1,) + (1,) * (b.ndim - 1))
    ultimo = np.where(~b, idx, -1)
    if inicios is not None:
        marca = np.full(t, -1)
        marca[inicios] = np.asarray(inicios) - 1
        ultimo = np.maximum(ultimo, np.maximum.accumulate(marca).reshape(idx.shape))
    return (idx - np.maximum.accumulate(ultimo, axis=0)).astype("int32")


def _comprimento(b):
    """Comprimento total da sequência de True a que cada dia pertence (0 fora delas)."""
    f = _corridas(b)
    g = _corridas(b[::-1])[::-1]
    return np.where(b, f + g - 1, 0)


# ----------------------------------------------------------------------------- limiares de onda
def limiar_percentil(datas, x, referencia=config.REFERENCIA, percentil=90, janela=5) -> np.ndarray:
    """Percentil de cada dia do calendário (365, ...) no período de referência.

    Para o dia d, junta os valores de d − janela//2 a d + janela//2 de todos os anos da referência
    (os dias vizinhos de 31/dez e 1º/jan vêm do ano anterior/seguinte, se houver dado). O 29/fev
    fica fora da climatologia. Percentil pelo método linear do numpy; resultado arredondado a 0,01.
    """
    datas = pd.DatetimeIndex(datas)
    x = np.asarray(x, "float32")
    manter = np.asarray(~((datas.month == 2) & (datas.day == 29)))
    d, xn = datas[manter], x[manter]
    h = janela // 2
    anos = range(referencia[0], referencia[1] + 1)
    resto = xn.shape[1:]
    xn = xn.reshape(len(d), -1)
    n = xn.shape[1]
    W = np.full((len(anos), 365 + 2 * h, n), np.nan, "float32")
    for k, y in enumerate(anos):
        p = int(np.searchsorted(d.values, np.datetime64(f"{y}-01-01")))
        if p >= len(d) or d[p] != pd.Timestamp(y, 1, 1) or p + 365 > len(d):
            raise ValueError(f"os dados não cobrem o ano {y} da referência")
        a, b = p - h, p + 365 + h
        a0, b0 = max(a, 0), min(b, len(d))
        W[k, a0 - a: (a0 - a) + (b0 - a0)] = xn[a0:b0]
    out = np.empty((365, n), "float32")
    passo = max(1, int(3e7 // (365 * len(anos) * janela)))
    for c0 in range(0, n, passo):
        c1 = min(c0 + passo, n)
        V = np.lib.stride_tricks.sliding_window_view(W[:, :, c0:c1], janela, axis=1)  # (ny, 365, n, j)
        V = V.transpose(1, 2, 0, 3).reshape(365, c1 - c0, -1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            f = np.nanpercentile if np.isnan(V).any() else np.percentile
            out[:, c0:c1] = f(V, percentil, axis=-1)
    return np.round(out, 2).reshape((365,) + resto)


@lru_cache(maxsize=None)
def _arquivo_limiar(nome):
    try:
        return download.arquivo(config.TAG_CLIM, nome)
    except (FileNotFoundError, ConnectionError):
        return None


def _limiar_pre(var, percentil, w):
    """Limiar (365, ny, nx) da release clim-v1, ou None."""
    r0, r1 = config.REFERENCIA
    arq = _arquivo_limiar(f"{var}_p{percentil}_{r0}-{r1}.nc")
    if arq is None:
        return None
    with xr.open_dataset(arq, engine="h5netcdf") as ds:
        return ds["limiar"].isel(lat=slice(w.i0, w.i1), lon=slice(w.j0, w.j1)).values.astype("float32")


# ----------------------------------------------------------------------------- leitura das células
def _tamanho(tag, nome):
    info = download.manifest().get(tag, {}).get(nome, {})
    s = info.get("size", 0)
    return s * (0.1 if (config.pasta_cache() / tag / nome).exists() else 1.0)


def _tiles(w, validos):
    t = config.TILE
    for r in range(w.i0 // t, (w.i1 - 1) // t + 1):
        for c in range(w.j0 // t, (w.j1 - 1) // t + 1):
            a0, a1 = max(r * t, w.i0), min((r + 1) * t, w.i1)
            b0, b1 = max(c * t, w.j0), min((c + 1) * t, w.j1)
            if validos[a0:a1, b0:b1].any():
                yield r, c, a0, a1, b0, b1


def _escolher_fonte(variaveis, ta, tb, w, validos):
    n_cel = int(validos[w.i0:w.i1, w.j0:w.j1].sum())
    partes = [p for v in variaveis for p in api._partes(v)]
    memoria = ((tb - ta).days + 1) * n_cel * 4 * (len(partes) + 1)
    anual = sum(_tamanho(config.tag_anual(p), f"{p}_{a}.nc") for p in partes for a in range(ta.year, tb.year + 1))
    tiles = sum(_tamanho(config.tag_tiles(p), f"{p}_r{r:02d}_c{c:02d}.nc")
                for p in partes for r, c, *_ in _tiles(w, validos))
    return "anual" if memoria <= LIMITE_MEMORIA and anual <= tiles else "tiles"


def _blocos_area(variaveis, ta, tb, w, fonte=None):
    """Gera (índices planos das células na janela, datas, {var: X (t, n)}) por bloco de células."""
    validos = areas.mascara_validos()
    fonte = fonte or _escolher_fonte(variaveis, ta, tb, w, validos)
    ny, nx = w.forma
    if fonte == "anual":
        ok = validos[w.i0:w.i1, w.j0:w.j1].ravel()
        cel = np.flatnonzero(ok)
        X, datas = {}, None
        for v in variaveis:
            partes = list(api._janela_anual(v, ta, tb, *w.fatia))
            datas = pd.DatetimeIndex(np.concatenate([p[0] for p in partes]))
            X[v] = np.concatenate([p[1].reshape(len(p[0]), -1)[:, cel] for p in partes])
        yield cel, datas, X
        return
    t = config.TILE
    for r, c, a0, a1, b0, b1 in _tiles(w, validos):
        sub = validos[a0:a1, b0:b1]
        ii, jj = np.nonzero(sub)
        cel = (ii + a0 - w.i0) * nx + (jj + b0 - w.j0)
        X, datas = {}, None
        for v in variaveis:
            soma = None
            for p in api._partes(v):
                da = api._abrir(download.arquivo(config.tag_tiles(p), f"{p}_r{r:02d}_c{c:02d}.nc"), p)
                da = da.sel(time=slice(ta, tb)).isel(lat=slice(a0 - r * t, a1 - r * t),
                                                     lon=slice(b0 - c * t, b1 - c * t))
                datas = pd.DatetimeIndex(da.time.values)
                arr = api._decodificar(da)[:, ii, jj]
                da.close()
                soma = arr if soma is None else soma + arr
            X[v] = soma / len(api._partes(v))
        yield cel, datas, X


# ----------------------------------------------------------------------------- motor
def _intervalo(t0, t1, antes, depois):
    lim0, lim1 = pd.Timestamp(f"{config.ANO_INI}-01-01"), pd.Timestamp(f"{config.ANO_FIM}-12-31")
    return max(lim0, t0 - pd.Timedelta(days=antes)), min(lim1, t1 + pd.Timedelta(days=depois))


def _rodar(calc, variaveis, t0, t1, ta, tb, lat, lon, A, escala, incompletos, interpolar, fonte=None):
    """Aplica calc(datas, X, nucleo, segs, cel) aos dados e devolve (tab, {nome: array}).

    calc devolve {nome: (n_periodos, n_celulas)}. Ponto: arrays (n_periodos,).
    Mapa: arrays (n_periodos, ny, nx) na janela da área.
    """
    def segs_de(datas):
        nucleo = np.asarray((datas >= t0) & (datas <= t1))
        tab, corte, manter = _segmentos(datas[nucleo], escala, incompletos, t0)
        return nucleo, (tab, corte, manter)

    if A is None:
        df = api.ponto(lat, lon, str(ta.date()), str(tb.date()), list(variaveis), interpolar)
        datas = pd.DatetimeIndex(df.index)
        X = {v: df[v].to_numpy("float32")[:, None] for v in variaveis}
        nucleo, segs = segs_de(datas)
        res = calc(datas, X, nucleo, segs, None)
        tab, _, manter = segs
        return tab[manter].reset_index(drop=True), {k: v[manter, 0] for k, v in res.items()}, df.attrs

    w = api.Janela.da_area(A)
    ny, nx = w.forma
    saida, tab = {}, None
    for cel, datas, X in _blocos_area(variaveis, ta, tb, w, fonte):
        nucleo, segs = segs_de(datas)
        tab, _, manter = segs
        for k, v in calc(datas, X, nucleo, segs, cel).items():
            if k not in saida:
                saida[k] = np.full((int(manter.sum()), ny * nx), np.nan, "float32")
            saida[k][:, cel] = v[manter]
    tab = tab[manter].reset_index(drop=True)
    return tab, {k: v.reshape(len(tab), ny, nx) for k, v in saida.items()}, {}


def _montar(tab, res, specs, A, lat, lon, escala, meta, attrs_ponto, suavizar, resolucao):
    """Ponto → DataFrame; mapa → Dataset (2D com escala None; senão com eixo time)."""
    if A is None:
        idx = pd.DatetimeIndex(tab["inicio"].values, name="inicio")
        df = pd.DataFrame({k: res[k] for k in specs}, index=idx)
        df.attrs.update(meta | dict(lat=lat, lon=lon, periodos=tab.set_index(idx),
                                    lat_celula=attrs_ponto.get("lat_celula"),
                                    lon_celula=attrs_ponto.get("lon_celula"),
                                    units={k: s["units"] for k, s in specs.items()},
                                    fonte="BR-DWGD", citacao=config.CITACAO))
        return df
    w = api.Janela.da_area(A)
    tempo = pd.DatetimeIndex(tab["inicio"].values)
    base = meta | api._attrs_area(A, pd.Timestamp(meta["inicio"]), pd.Timestamp(meta["fim"]))
    dados, medias = {}, {}
    for k, s in specs.items():
        attrs = base | s
        if escala is None:
            dados[k] = api._saida(res[k][0], A, w, attrs, k, suavizar=suavizar, resolucao=resolucao)
        else:
            da = api._saida(res[k], A, w, attrs, k, ("time",), {"time": tempo}, suavizar, resolucao)
            medias[f"media_area_{k}"] = da["media_area"].values
            dados[k] = da.drop_vars("media_area")
    ds = xr.Dataset(dados, attrs=base)
    for k, m in medias.items():          # média da área de cada variável ao longo de time
        ds.coords[k] = ("time", m)
    return ds


def _unico(out, k, specs, A):
    """Ponto → Series; mapa → DataArray, com os atributos do conjunto."""
    x = out[k]
    x.attrs = dict(out.attrs) | specs[k] if A is None else x.attrs | dict(out.attrs) | specs[k]
    if A is None:
        x.attrs["units"] = specs[k]["units"]
    return x


def _preparar(inicio, fim, escala, lat, lon, area, codigo, uf):
    t0, t1 = api._datas(inicio, fim)
    escala = esc._escala(escala) if escala is not None else None
    A = _onde(lat, lon, area, codigo, uf)
    return t0, t1, escala, A


def _meta(t0, t1, escala, **kw):
    return dict(inicio=str(t0.date()), fim=str(t1.date()), escala=str(escala or "periodo")) | kw


# ----------------------------------------------------------------------------- dias sem chuva
def dias_sem_chuva(inicio: str, fim: str, lat: float | None = None, lon: float | None = None, *,
                   area: str | None = None, codigo=None, uf: str | None = None, escala: str | None = None,
                   limiar: float = 1.0, incompletos: bool = False, interpolar: bool = False,
                   suavizar: bool = True, resolucao: float | None = None):
    """Número de dias sem chuva (pr < limiar) em cada período.

    limiar  1 mm por padrão (dia seco do ETCCDI). O MapBiomas conta dias com 0 mm a partir do
            GPM; numa grade interpolada como o BR-DWGD quase todo dia tem alguma chuva fraca, então
            "0 mm" quase nunca acontece. Use limiar=0.1 para algo próximo de "sem chuva medida".

    Ponto → Series; mapa → DataArray (2D com escala None; senão time, lat, lon).
    """
    t0, t1, escala, A = _preparar(inicio, fim, escala, lat, lon, area, codigo, uf)

    def calc(datas, X, nucleo, segs, cel):
        _, corte, _ = segs
        seco = (X["pr"][nucleo] < limiar) & np.isfinite(X["pr"][nucleo])
        return {"dias_sem_chuva": _reduz(seco, corte, "soma")}

    tab, res, ap = _rodar(calc, ["pr"], t0, t1, t0, t1, lat, lon, A, escala, incompletos, interpolar)
    specs = {"dias_sem_chuva": dict(nome=f"dias sem chuva (pr < {limiar:g} mm)", units="dias",
                                    rotulo="Dias sem chuva", cmap="YlOrBr", variavel="dias_sem_chuva")}
    out = _montar(tab, res, specs, A, lat, lon, escala, _meta(t0, t1, escala, limiar=limiar), ap,
                  suavizar, resolucao)
    return _unico(out, "dias_sem_chuva", specs, A)


# ----------------------------------------------------------------------------- chuva persistente
def chuva_persistente(inicio: str, fim: str, lat: float | None = None, lon: float | None = None, *,
                      area: str | None = None, codigo=None, uf: str | None = None, escala: str | None = None,
                      limiar: float = 60.0, janela: int = 3, incompletos: bool = False,
                      interpolar: bool = False, suavizar: bool = True, resolucao: float | None = None):
    """Dias de chuva persistente: dias que pertencem a alguma janela de `janela` dias consecutivos
    com soma ≥ `limiar` mm (padrão 3 dias e 60 mm, como no MapBiomas Atmosfera, adaptado do ETCCDI).

    Ponto → Series; mapa → DataArray.
    """
    t0, t1, escala, A = _preparar(inicio, fim, escala, lat, lon, area, codigo, uf)
    ta, tb = _intervalo(t0, t1, janela - 1, janela - 1)

    def calc(datas, X, nucleo, segs, cel):
        _, corte, _ = segs
        pr = np.nan_to_num(X["pr"].astype("float64"))
        c = np.concatenate([np.zeros((1,) + pr.shape[1:]), np.cumsum(pr, 0)])
        soma = np.full(pr.shape, -np.inf)
        soma[janela - 1:] = c[janela:] - c[:-janela]       # soma da janela que termina no dia
        fim_ok = soma >= limiar
        marcado = np.zeros(pr.shape, bool)
        for k in range(janela):                            # marca os `janela` dias de cada janela
            marcado[:len(pr) - k] |= fim_ok[k:]
        return {"dias_chuva_persistente": _reduz(marcado[nucleo], corte, "soma")}

    tab, res, ap = _rodar(calc, ["pr"], t0, t1, ta, tb, lat, lon, A, escala, incompletos, interpolar)
    k = "dias_chuva_persistente"
    specs = {k: dict(nome=f"dias de chuva persistente (≥ {limiar:g} mm em {janela} dias)", units="dias",
                     rotulo="Dias de chuva persistente", cmap="PuBu", variavel=k)}
    out = _montar(tab, res, specs, A, lat, lon, escala, _meta(t0, t1, escala, limiar=limiar, janela=janela),
                  ap, suavizar, resolucao)
    return _unico(out, k, specs, A)


# ----------------------------------------------------------------------------- ondas de calor/frio
def _ondas(tipo, inicio, fim, lat, lon, area, codigo, uf, escala, referencia, percentil, min_dias,
           janela, incompletos, interpolar, suavizar, resolucao):
    var = "Tmax" if tipo == "calor" else "Tmin"
    frio = tipo == "frio"
    ref = _ref(referencia)
    t0, t1, escala, A = _preparar(inicio, fim, escala, lat, lon, area, codigo, uf)
    diario = escala == "diario"
    if diario and A is not None:
        raise ValueError("escala='diario' só no ponto; no mapa use None, 'semanal', 'decendial', 'mensal' ou 'anual'")
    escala_seg = None if diario else escala
    h = janela // 2

    pre = None
    padrao = ref == config.REFERENCIA and janela == 5 and percentil == (10 if frio else 90)
    if A is not None and padrao:
        pre = _limiar_pre(var, percentil, api.Janela.da_area(A))
    ta, tb = _intervalo(t0, t1, MARGEM_ONDA, MARGEM_ONDA)
    if pre is None:   # o limiar é calculado: os dados precisam cobrir a referência
        ra, rb = pd.Timestamp(ref[0], 1, 1) - pd.Timedelta(days=h), pd.Timestamp(ref[1], 12, 31) + pd.Timedelta(days=h)
        ta, tb = _intervalo(min(ta, ra), max(tb, rb), 0, 0)
    diarios = {}

    def calc(datas, X, nucleo, segs, cel):
        x = X[var]
        lim = pre.reshape(365, -1)[:, cel] if pre is not None else limiar_percentil(datas, x, ref, percentil, janela)
        L = lim[esc.dia365(datas) - 1]
        with np.errstate(invalid="ignore"):
            acima = (x < L) if frio else (x > L)
        acima &= np.isfinite(x)
        dur = _comprimento(acima)
        onda = acima & (dur >= min_dias)
        prox = np.zeros_like(onda)
        prox[:-1] = onda[1:]
        fim_ev = onda & ~prox
        dur_fim = np.where(fim_ev, dur, 0)
        f = _corridas(acima)
        idx = np.arange(len(x)).reshape(-1, *([1] * (x.ndim - 1)))
        borda = onda & ((f == idx + 1) | ((idx + (dur - f)) == len(x) - 1))   # evento toca o início/fim dos dados
        if diario:
            diarios.update(x=x[nucleo, 0], L=L[nucleo, 0], acima=acima[nucleo, 0], onda=onda[nucleo, 0],
                           dur=np.where(onda, dur, 0)[nucleo, 0], datas=datas[nucleo])
        _, corte, _ = segs
        n_ev = _reduz(fim_ev[nucleo], corte, "soma")
        dmax = _reduz(dur_fim[nucleo], corte, "max")
        with np.errstate(invalid="ignore", divide="ignore"):
            return {"dias": _reduz(onda[nucleo], corte, "soma"),
                    "eventos": n_ev,
                    "duracao_max": np.where(n_ev > 0, dmax, np.nan),
                    "duracao_media": np.where(n_ev > 0, _reduz(dur_fim[nucleo], corte, "soma") / n_ev, np.nan),
                    "qc": _reduz(borda[nucleo], corte, "max")}

    tab, res, ap = _rodar(calc, [var], t0, t1, ta, tb, lat, lon, A, escala_seg, incompletos, interpolar)
    nome = "onda de calor" if not frio else "onda de frio"
    meta = _meta(t0, t1, escala, tipo=nome, variavel=var, referencia=f"{ref[0]}–{ref[1]}", percentil=percentil,
                 min_dias=min_dias, janela=janela,
                 limiar_fonte=config.TAG_CLIM if pre is not None else "calculado",
                 definicao=(f"dias com {var} {'<' if frio else '>'} percentil {percentil} do dia do calendário "
                            f"({ref[0]}–{ref[1]}, janela de {janela} dias) em sequências de ≥ {min_dias} dias"))
    if diario:
        df = pd.DataFrame({var: diarios["x"], "limiar": diarios["L"], "acima": diarios["acima"],
                           "onda": diarios["onda"], "duracao": diarios["dur"]},
                          index=pd.DatetimeIndex(diarios["datas"], name="data"))
        df.attrs.update(meta | dict(lat=lat, lon=lon, fonte="BR-DWGD", citacao=config.CITACAO))
        return df
    cm = "YlOrRd" if not frio else "PuBu"
    specs = {"dias": dict(nome=f"dias de {nome}", units="dias", rotulo=f"Dias de {nome}", cmap=cm),
             "eventos": dict(nome=f"eventos de {nome} (pelo dia em que terminam)", units="eventos",
                             rotulo=f"Eventos de {nome}", cmap=cm),
             "duracao_max": dict(nome=f"duração máxima da {nome}", units="dias",
                                 rotulo=f"Duração máxima da {nome}", cmap=cm),
             "duracao_media": dict(nome=f"duração média da {nome}", units="dias",
                                   rotulo=f"Duração média da {nome}", cmap=cm)}
    for s in specs.values():
        s["variavel"] = f"onda_{tipo}"
    out = _montar(tab, res, specs | {"qc": dict(nome="evento incompleto na borda dos dados", units="")},
                  A, lat, lon, escala, meta, ap, suavizar, resolucao)
    if A is None:
        out["eventos"] = out["eventos"].astype(int)
        out["dias"] = out["dias"].astype(int)
        out["qc"] = out["qc"].astype(bool)
    return out


def ondas_calor(inicio: str, fim: str, lat: float | None = None, lon: float | None = None, *,
                area: str | None = None, codigo=None, uf: str | None = None, escala: str | None = None,
                referencia=config.REFERENCIA, percentil: int = 90, min_dias: int = 6, janela: int = 5,
                incompletos: bool = False, interpolar: bool = False, suavizar: bool = True,
                resolucao: float | None = None):
    """Ondas de calor (WSDI do ETCCDI, como no MapBiomas Atmosfera, Coleção 2).

    Dia de onda de calor: Tmax > percentil 90 de Tmax daquele dia do calendário, calculado na
    `referencia` (padrão 1991–2020) com uma janela de 5 dias centrada no dia, e que pertence a uma
    sequência de pelo menos `min_dias` (6) dias consecutivos acima do limiar. O 29/fev usa o
    limiar de 28/fev.

    Em cada período: dias (de onda), eventos (eventos que terminam no período: um evento conta
    no período em que acaba), duracao_max e duracao_media (dos eventos que terminam no período;
    NaN sem evento) e qc (True se algum evento toca a borda dos dados lidos e pode estar
    incompleto). Os dias de onda contam no período em que acontecem.

    escala   None (padrão): o período [inicio, fim] inteiro; 'semanal', 'decendial', 'mensal',
             'anual'; ou 'diario' (só no ponto: Tmax, limiar e a marcação de cada dia).

    Velocidade: no mapa com a referência 1991–2020 e os parâmetros padrão, o limiar vem pronto da
    release clim-v1, e só os dados do período são lidos. Com outra referência, percentil ou janela,
    o limiar é calculado dos dados diários da referência: no ponto isso leva alguns segundos; num
    estado, de 10 s a 1 min; no Brasil, baixa os tiles de Tmax (≈2,4 GB) e leva ≈15–20 min.

    Ponto → DataFrame (índice: início do período); mapa → Dataset (dias, eventos, duracao_max,
    duracao_media, qc).
    """
    return _ondas("calor", inicio, fim, lat, lon, area, codigo, uf, escala, referencia, percentil,
                  min_dias, janela, incompletos, interpolar, suavizar, resolucao)


def ondas_frio(inicio: str, fim: str, lat: float | None = None, lon: float | None = None, *,
               area: str | None = None, codigo=None, uf: str | None = None, escala: str | None = None,
               referencia=config.REFERENCIA, percentil: int = 10, min_dias: int = 6, janela: int = 5,
               incompletos: bool = False, interpolar: bool = False, suavizar: bool = True,
               resolucao: float | None = None):
    """Ondas de frio (CSDI do ETCCDI): como ondas_calor, com Tmin < percentil 10 de Tmin."""
    return _ondas("frio", inicio, fim, lat, lon, area, codigo, uf, escala, referencia, percentil,
                  min_dias, janela, incompletos, interpolar, suavizar, resolucao)


# ----------------------------------------------------------------------------- índices ETCCDI
INDICES = {
    "PRCPTOT": ("pr", "mm", "chuva total nos dias com pr ≥ 1 mm"),
    "SDII": ("pr", "mm dia-1", "intensidade: PRCPTOT / nº de dias com pr ≥ 1 mm"),
    "R1mm": ("pr", "dias", "dias com pr ≥ 1 mm"),
    "R10mm": ("pr", "dias", "dias com pr ≥ 10 mm"),
    "R20mm": ("pr", "dias", "dias com pr ≥ 20 mm"),
    "Rx1day": ("pr", "mm", "maior chuva em 1 dia"),
    "Rx5day": ("pr", "mm", "maior chuva em 5 dias consecutivos (janela que termina no período)"),
    "CDD": ("pr", "dias", "maior sequência de dias com pr < 1 mm (dentro do período)"),
    "CWD": ("pr", "dias", "maior sequência de dias com pr ≥ 1 mm (dentro do período)"),
    "TXx": ("Tmax", "°C", "maior Tmax"),
    "TXn": ("Tmax", "°C", "menor Tmax"),
    "TNx": ("Tmin", "°C", "maior Tmin"),
    "TNn": ("Tmin", "°C", "menor Tmin"),
    "SU": ("Tmax", "dias", "dias de verão: Tmax > 25 °C"),
    "TR": ("Tmin", "dias", "noites tropicais: Tmin > 20 °C"),
    "FD": ("Tmin", "dias", "dias de geada (ETCCDI): Tmin < 0 °C"),
    "DTR": ("Tmax+Tmin", "°C", "amplitude térmica média: média de Tmax − Tmin"),
}


def _calc_indice(nome, X, nucleo, corte, starts):
    pr = X.get("pr")
    if pr is not None:
        p = pr[nucleo]
        ok = np.isfinite(p)
    if nome == "PRCPTOT":
        return _reduz(np.where(ok & (p >= 1), p, 0), corte, "soma")
    if nome == "R1mm":
        return _reduz(ok & (p >= 1), corte, "soma")
    if nome == "SDII":
        tot = _reduz(np.where(ok & (p >= 1), p, 0), corte, "soma")
        n = _reduz(ok & (p >= 1), corte, "soma")
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(n > 0, tot / n, np.nan)
    if nome in ("R10mm", "R20mm"):
        return _reduz(ok & (p >= float(nome[1:3])), corte, "soma")
    if nome == "Rx1day":
        return _reduz(p, corte, "max")
    if nome == "Rx5day":
        c = np.concatenate([np.zeros((1,) + pr.shape[1:]), np.cumsum(np.nan_to_num(pr.astype("float64")), 0)])
        r5 = np.full(pr.shape, np.nan)
        r5[4:] = c[5:] - c[:-5]
        return _reduz(r5[nucleo], corte, "max")
    if nome in ("CDD", "CWD"):
        b = (ok & (p < 1)) if nome == "CDD" else (ok & (p >= 1))
        return _reduz(_corridas(b, starts), corte, "max")
    tx, tn = X.get("Tmax"), X.get("Tmin")
    tx = tx[nucleo] if tx is not None else None
    tn = tn[nucleo] if tn is not None else None
    with np.errstate(invalid="ignore"):
        if nome == "TXx":
            return _reduz(tx, corte, "max")
        if nome == "TXn":
            return _reduz(tx, corte, "min")
        if nome == "TNx":
            return _reduz(tn, corte, "max")
        if nome == "TNn":
            return _reduz(tn, corte, "min")
        if nome == "SU":
            return _reduz(tx > 25, corte, "soma")
        if nome == "TR":
            return _reduz(tn > 20, corte, "soma")
        if nome == "FD":
            return _reduz(tn < 0, corte, "soma")
        if nome == "DTR":
            n = np.diff(np.r_[corte, len(tx)]).reshape((-1,) + (1,) * (tx.ndim - 1))
            return _reduz(tx - tn, corte, "soma") / n
    raise ValueError(nome)


def indices(inicio: str, fim: str, lat: float | None = None, lon: float | None = None, *,
            area: str | None = None, codigo=None, uf: str | None = None, nomes=None,
            escala: str | None = "anual", incompletos: bool = False, interpolar: bool = False,
            suavizar: bool = True, resolucao: float | None = None):
    """Índices de extremos do ETCCDI (Zhang et al., 2011) calculados dos dados diários.

    nomes   lista de índices (padrão: todos de brdwgd.extremos.INDICES).
    escala  'anual' (padrão, como no ETCCDI), 'mensal', ... ou None (o período inteiro).

    CDD e CWD são contados dentro de cada período (uma sequência que atravessa a virada do
    período é dividida). Rx5day usa a soma dos 5 dias que terminam em cada dia do período.

    Ponto → DataFrame (uma coluna por índice); mapa → Dataset (uma variável por índice).
    """
    nomes = list(INDICES) if nomes is None else ([nomes] if isinstance(nomes, str) else list(nomes))
    for n in nomes:
        if n not in INDICES:
            raise ValueError(f"índice {n!r} desconhecido; use {list(INDICES)}")
    t0, t1, escala, A = _preparar(inicio, fim, escala, lat, lon, area, codigo, uf)
    if escala == "diario":
        raise ValueError("indices usa escala None, 'semanal', 'decendial', 'mensal' ou 'anual'")
    variaveis = sorted({v for n in nomes for v in INDICES[n][0].split("+")}, key=list(config.VARIAVEIS).index)
    ta, tb = _intervalo(t0, t1, 4 if "Rx5day" in nomes else 0, 0)

    def calc(datas, X, nucleo, segs, cel):
        _, corte, _ = segs
        return {n: _calc_indice(n, X, nucleo, corte, corte) for n in nomes}

    tab, res, ap = _rodar(calc, variaveis, t0, t1, ta, tb, lat, lon, A, escala, incompletos, interpolar)
    cores = {"pr": "YlGnBu", "Tmax": "YlOrRd", "Tmin": "RdYlBu_r", "Tmax+Tmin": "YlOrRd"}
    specs = {n: dict(nome=f"{n}: {INDICES[n][2]}", units=INDICES[n][1], rotulo=n, variavel=n,
                     cmap="YlOrBr" if n == "CDD" else cores[INDICES[n][0]]) for n in nomes}
    return _montar(tab, res, specs, A, lat, lon, escala, _meta(t0, t1, escala), ap, suavizar, resolucao)


# ----------------------------------------------------------------------------- contagem por limiar
_OPERADORES = {">": np.greater, ">=": np.greater_equal, "<": np.less, "<=": np.less_equal}


def dias_limiar(variavel: str, inicio: str, fim: str, lat: float | None = None, lon: float | None = None, *,
                limiar: float, operador: str = ">=", area: str | None = None, codigo=None, uf: str | None = None,
                escala: str | None = None, incompletos: bool = False, interpolar: bool = False,
                suavizar: bool = True, resolucao: float | None = None):
    """Número de dias em que `variavel operador limiar` (por exemplo Tmin <= 3 para risco de geada,
    Tmax >= 35 para estresse térmico).

    Ponto → Series; mapa → DataArray.
    """
    var = api._var(variavel)
    if operador not in _OPERADORES:
        raise ValueError(f"operador deve ser um de {list(_OPERADORES)}")
    t0, t1, escala, A = _preparar(inicio, fim, escala, lat, lon, area, codigo, uf)
    op = _OPERADORES[operador]

    def calc(datas, X, nucleo, segs, cel):
        _, corte, _ = segs
        with np.errstate(invalid="ignore"):
            return {"dias": _reduz(op(X[var][nucleo], limiar), corte, "soma")}

    tab, res, ap = _rodar(calc, [var], t0, t1, t0, t1, lat, lon, A, escala, incompletos, interpolar)
    u = config.VARIAVEIS[var]["units"]
    specs = {"dias": dict(nome=f"dias com {var} {operador} {limiar:g} {u}", units="dias",
                          rotulo=f"Dias com {var} {operador} {limiar:g} {u}",
                          cmap="PuBu" if operador.startswith("<") else "YlOrRd", variavel=f"dias_{var}")}
    out = _montar(tab, res, specs, A, lat, lon, escala,
                  _meta(t0, t1, escala, variavel=var, limiar=limiar, operador=operador), ap, suavizar, resolucao)
    return _unico(out, "dias", specs, A)
