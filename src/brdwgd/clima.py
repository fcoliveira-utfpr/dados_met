"""Climatologia: normal, anomalia e tendência, num ponto ou em mapa (município, estado, Brasil).

Todas as funções aceitam o local de duas formas:

    lat=..., lon=...                      → ponto (pandas)
    area=..., codigo=..., uf=...          → mapa (xarray), com a média da área em media_area

Métodos (ver docs/FORMULAS.md §8 e o ATBD do MapBiomas Atmosfera, Coleção 2, §2.3):

    normal     média (ou desvio-padrão) de cada período do ano no período de referência
               (padrão: normal climatológica padrão da OMM, 1991–2020).
    anomalia   valor − normal (absoluta), 100 × (valor/normal − 1) (relativa) ou
               (valor − normal)/desvio (padronizada).
    tendencia  teste de Mann-Kendall e declividade de Sen, por década.
"""
from __future__ import annotations

import math
from functools import lru_cache
from statistics import NormalDist

import numpy as np
import pandas as pd
import xarray as xr

from . import api, areas, config, download, escala as esc

TIPOS_ANOMALIA = ("absoluta", "relativa", "padronizada")


# ----------------------------------------------------------------------------- local
def _onde(lat, lon, area, codigo, uf):
    """None para ponto; Area para mapa."""
    if lat is not None or lon is not None:
        if lat is None or lon is None:
            raise ValueError("informe lat e lon juntos")
        if area is not None:
            raise ValueError("use lat/lon (ponto) ou area= (mapa), não os dois")
        return None
    if area is None:
        raise ValueError("informe lat e lon (ponto) ou area= ('municipio', 'estado' ou 'brasil')")
    return areas.area(area, codigo, uf)


def _ref(referencia):
    r0, r1 = (int(x) for x in referencia)
    if r1 < r0 or r0 < config.ANO_INI or r1 > config.ANO_FIM:
        raise ValueError(f"referencia deve estar entre {config.ANO_INI} e {config.ANO_FIM}")
    return r0, r1


def _escala_clima(escala):
    e = esc._escala(escala)
    return e


def _periodo(datas, escala):
    """Número do período no ano; na escala diária, o dia do ano sem 29/fev (ver escala.dia365)."""
    if escala == "diario":
        return esc.dia365(datas)
    return esc.periodos(datas, escala)["periodo"].values


# ----------------------------------------------------------------------------- normais (mapa)
@lru_cache(maxsize=None)
def _arquivo_clim(nome):
    """Caminho do arquivo da release clim-v1, ou None se ainda não publicado/sem conexão."""
    try:
        return download.arquivo(config.TAG_CLIM, nome)
    except (FileNotFoundError, ConnectionError):
        return None


def _normal_pre(var, escala, w):
    """(periodos, média, dp) da release clim-v1 (1991–2020, agregação padrão), ou None."""
    if escala not in ("semanal", "decendial", "mensal", "anual"):
        return None
    arq = _arquivo_clim(f"{var}_normal_{config.REFERENCIA[0]}-{config.REFERENCIA[1]}.nc")
    if arq is None:
        return None
    with xr.open_dataset(arq, engine="h5netcdf") as ds:
        m = ds[f"media_{escala}"].isel(lat=slice(w.i0, w.i1), lon=slice(w.j0, w.j1))
        d = ds[f"dp_{escala}"].isel(lat=slice(w.i0, w.i1), lon=slice(w.j0, w.j1))
        return m[m.dims[0]].values.astype(int), m.values.astype("float32"), d.values.astype("float32")


def _normal_grade(var, ref, escala, agregacao, w, usar_pre=True):
    """Normal na grade grossa da janela: (periodos, média (np, ny, nx), dp (np, ny, nx), fonte)."""
    padrao = agregacao == esc.agregacao_padrao(var)
    if usar_pre and padrao and ref == config.REFERENCIA:
        pre = _normal_pre(var, escala, w)
        if pre is not None:
            return (*pre, config.TAG_CLIM)
    t0, t1 = pd.Timestamp(ref[0], 1, 1), pd.Timestamp(ref[1], 12, 31)
    n_max = {"diario": 365, "semanal": 52, "decendial": 36, "mensal": 12, "anual": 1}[escala]
    s = s2 = None
    n = np.zeros(n_max)

    def acumula(p, x):
        nonlocal s, s2
        if s is None:
            s = np.zeros((n_max,) + x.shape[1:])
            s2 = np.zeros_like(s)
        x = x.astype("float64")
        np.add.at(s, p - 1, x)
        np.add.at(s2, p - 1, x * x)
        np.add.at(n, p - 1, 1)

    if escala in ("mensal", "anual") and agregacao in ("soma", "media"):
        tab, x = api._escala_mensal(var, t0, t1, w, escala, agregacao)
        acumula(tab["periodo"].values, x)
    else:
        for d, v in api._janela_anual(var, t0, t1, *w.fatia):
            if escala == "diario":
                manter = ~((d.month == 2) & (d.day == 29))
                d, v = d[manter], v[np.asarray(manter)]
                acumula(esc.dia365(d), v)
            else:
                tab, x = esc.agregar_array(d, v, escala, agregacao)
                acumula(tab["periodo"].values, x)
    nn = n.reshape((-1,) + (1,) * (s.ndim - 1))
    media = s / nn
    with np.errstate(invalid="ignore", divide="ignore"):
        dp = np.sqrt(np.maximum(s2 - nn * media ** 2, 0) / (nn - 1))
    return np.arange(1, n_max + 1), media.astype("float32"), dp.astype("float32"), "calculada"


# ----------------------------------------------------------------------------- normal
def _nome_ref(ref):
    return f"{ref[0]}–{ref[1]}"


def normal(variavel, lat: float | None = None, lon: float | None = None, *, area: str | None = None,
           codigo=None, uf: str | None = None, escala: str = "mensal", agregacao: str | None = None,
           referencia=config.REFERENCIA, estatistica: str = "media", interpolar: bool = False,
           suavizar: bool = True, resolucao: float | None = None):
    """Normal climatológica: média de cada período do ano no período de referência.

    variavel     pr, Tmax, Tmin, Tmed, Rs, RH, u2 ou ET; no ponto, também uma lista.
    lat, lon     ponto → DataFrame (índice 'periodo', uma coluna por variável).
    area, codigo, uf  mapa → DataArray (periodo, lat, lon); com escala='anual', um mapa 2D.
    escala       'mensal' (12), 'decendial' (36), 'semanal' (52), 'anual' (1) ou 'diario'
                 (365, calendário sem 29/fev).
    agregacao    dentro de cada período (None = soma para pr/ET, média para as demais).
    referencia   (ano inicial, ano final); padrão (1991, 2020), a normal padrão da OMM.
    estatistica  'media' ou 'dp' (desvio-padrão amostral entre os anos, n − 1).

    No mapa, a normal 1991–2020 com a agregação padrão vem pronta da release clim-v1 (rápido);
    outras referências ou agregações são calculadas a partir dos dados diários (mais lento).
    """
    escala = _escala_clima(escala)
    ref = _ref(referencia)
    if estatistica not in ("media", "dp"):
        raise ValueError("estatistica deve ser 'media' ou 'dp'")
    A = _onde(lat, lon, area, codigo, uf)
    if A is None:
        variaveis = [variavel] if isinstance(variavel, str) else list(variavel)
        cols = {}
        for v in variaveis:
            api._var(v)
            agg = agregacao or esc.agregacao_padrao(v)
            s = api.ponto(lat, lon, f"{ref[0]}-01-01", f"{ref[1]}-12-31", v, interpolar,
                          escala if escala != "diario" else "diario", {v: agg})[v]
            if escala == "diario":
                s = s[~((s.index.month == 2) & (s.index.day == 29))]
            g = s.groupby(_periodo(s.index, escala))
            cols[v] = g.mean() if estatistica == "media" else g.std(ddof=1)
        df = pd.DataFrame(cols)
        df.index.name = "periodo"
        df.attrs.update(lat=lat, lon=lon, escala=escala, referencia=_nome_ref(ref), estatistica=estatistica,
                        fonte="BR-DWGD", citacao=config.CITACAO)
        return df

    var = api._var(variavel)
    agg = agregacao or esc.agregacao_padrao(var)
    w = api.Janela.da_area(A)
    per, media, dp, fonte = _normal_grade(var, ref, escala, agg, w)
    campo = media if estatistica == "media" else dp
    nome = config.VARIAVEIS[var]["nome"]
    attrs = dict(variavel=var, nome=f"normal {_nome_ref(ref)} de {nome}", units=api._unidade(var, agg),
                 agregacao=agg, escala=escala, referencia=_nome_ref(ref), estatistica=estatistica,
                 fonte_normal=fonte) | api._attrs_area(A)
    if estatistica == "dp":
        attrs["nome"] = f"desvio-padrão {_nome_ref(ref)} de {nome}"
        attrs["rotulo"] = f"Desvio-padrão de {nome}"
    if escala == "anual":
        return api._saida(campo[0], A, w, attrs, var, suavizar=suavizar, resolucao=resolucao)
    return api._saida(campo, A, w, attrs, var, ("periodo",), {"periodo": per}, suavizar, resolucao)


# ----------------------------------------------------------------------------- anomalia
def _calcular_anomalia(x, m, d, tipo):
    x, m, d = (np.asarray(v, "float64") for v in (x, m, d))
    with np.errstate(invalid="ignore", divide="ignore"):
        if tipo == "absoluta":
            return x - m
        if tipo == "relativa":
            return np.where(m != 0, 100 * (x / m - 1), np.nan)
        return np.where(d > 0, (x - m) / d, np.nan)


def _janela_ano(t, ano):
    """Mesma data do calendário no ano `ano` (29/fev → 28/fev em ano não bissexto)."""
    if t.month == 2 and t.day == 29 and not pd.Timestamp(ano, 1, 1).is_leap_year:
        return pd.Timestamp(ano, 2, 28)
    return pd.Timestamp(ano, t.month, t.day)


def _anos_ref_janela(t0, t1, ref):
    """Pares (início, fim) da mesma janela do calendário em cada ano da referência."""
    k = t1.year - t0.year
    if k > 1 or (k == 1 and (t1.month, t1.day) >= (t0.month, t0.day)):
        raise ValueError("com escala=None o período deve ter no máximo 1 ano; use escala='anual'")
    return [(_janela_ano(t0, y), _janela_ano(t1, y + k)) for y in range(ref[0], ref[1] + 1 - k)]


def anomalia(variavel: str, inicio: str, fim: str, lat: float | None = None, lon: float | None = None, *,
             area: str | None = None, codigo=None, uf: str | None = None, escala: str | None = "mensal",
             tipo: str = "absoluta", agregacao: str | None = None, referencia=config.REFERENCIA,
             incompletos: bool = False, interpolar: bool = False, suavizar: bool = True,
             resolucao: float | None = None):
    """Anomalia em relação à normal climatológica.

    escala   'mensal', 'decendial', 'semanal', 'anual', 'diario' (dia do ano) ou None: o período
             inteiro como uma janela do calendário (por exemplo, out–mar de uma safra), comparado
             com a mesma janela em cada ano da referência. Com None, o período tem no máximo 1 ano.
    tipo     'absoluta' (valor − normal, na unidade da variável), 'relativa' (%, usual para
             chuva) ou 'padronizada' (desvios-padrão).

    Ponto → DataFrame (índice: início do período) com valor, normal, dp e anomalia.
    Mapa  → DataArray (time, lat, lon), ou 2D com escala None; a coordenada/atributo media_area
            traz a média espacial da anomalia.
    """
    if tipo not in TIPOS_ANOMALIA:
        raise ValueError(f"tipo deve ser um de {TIPOS_ANOMALIA}")
    var = api._var(variavel)
    t0, t1 = api._datas(inicio, fim)
    ref = _ref(referencia)
    escala = _escala_clima(escala) if escala is not None else None
    agg = agregacao or esc.agregacao_padrao(var)
    A = _onde(lat, lon, area, codigo, uf)
    nome = config.VARIAVEIS[var]["nome"]
    unid = {"absoluta": api._unidade(var, agg), "relativa": "%", "padronizada": "desvios-padrão"}[tipo]
    meta = dict(variavel=var, tipo=tipo, agregacao=agg, escala=str(escala or "periodo"),
                referencia=_nome_ref(ref), inicio=str(t0.date()), fim=str(t1.date()))

    if A is None:
        if escala is None:
            janelas = _anos_ref_janela(t0, t1, ref)
            ini = min(a for a, _ in janelas)
            s = api.ponto(lat, lon, str(min(ini, t0).date()), str(max(janelas[-1][1], t1).date()), var,
                          interpolar)[var]
            red = {"soma": "sum", "media": "mean", "max": "max", "min": "min"}[agg]
            hist = np.array([getattr(s[a:b], red)() for a, b in janelas])
            x = getattr(s[t0:t1], red)()
            m, d = hist.mean(), hist.std(ddof=1)
            out = pd.DataFrame({"valor": [x], "normal": [m], "dp": [d],
                                "anomalia": [_calcular_anomalia(x, m, d, tipo)]},
                               index=pd.DatetimeIndex([t0], name="inicio"))
        else:
            s = api.ponto(lat, lon, inicio, fim, var, interpolar, escala, {var: agg}, incompletos)[var]
            n = normal(var, lat, lon, escala=escala, agregacao=agg, referencia=ref, interpolar=interpolar)[var]
            dp = normal(var, lat, lon, escala=escala, agregacao=agg, referencia=ref, estatistica="dp",
                        interpolar=interpolar)[var] if tipo == "padronizada" else None
            p = _periodo(s.index, escala)
            m = n.reindex(p).values
            d = dp.reindex(p).values if dp is not None else np.full(len(p), np.nan)
            out = pd.DataFrame({"valor": s.values, "normal": m, "dp": d,
                                "anomalia": _calcular_anomalia(s.values, m, d, tipo)},
                               index=pd.DatetimeIndex(s.index, name="inicio" if escala != "diario" else "data"))
            if "periodos" in s.attrs:
                out.attrs["periodos"] = s.attrs["periodos"]
        if tipo != "padronizada":
            out = out.drop(columns="dp")
        out.attrs.update(meta | dict(lat=lat, lon=lon, units=unid, fonte="BR-DWGD", citacao=config.CITACAO))
        return out

    w = api.Janela.da_area(A)
    rotulo = {"absoluta": f"Anomalia de {nome}", "relativa": f"Anomalia de {nome}",
              "padronizada": f"Anomalia padronizada de {nome}"}[tipo]
    attrs = meta | dict(nome=f"anomalia de {nome}", units=unid, rotulo=rotulo, divergente=1,
                        cmap="BrBG" if var in ("pr", "RH") else "RdBu_r") | api._attrs_area(A, t0, t1)
    if escala is None:
        hist = np.stack([api._grosso(var, a, b, w, agg, None)[1] for a, b in _anos_ref_janela(t0, t1, ref)])
        x = api._grosso(var, t0, t1, w, agg, None)[1]
        an = _calcular_anomalia(x, hist.mean(0), hist.std(0, ddof=1), tipo)
        return api._saida(an, A, w, attrs, f"anomalia_{var}", suavizar=suavizar, resolucao=resolucao)
    agg_g, esc_g = (agg, escala) if escala != "diario" else (None, None)
    tempo, x, _ = api._grosso(var, t0, t1, w, agg_g, esc_g, incompletos)   # 29/fev usa a normal de 28/fev
    per, media, dp, fonte = _normal_grade(var, ref, escala, agg, w)
    k = np.searchsorted(per, _periodo(tempo, escala))
    an = _calcular_anomalia(x, media[k], dp[k], tipo)
    attrs["fonte_normal"] = fonte
    return api._saida(an, A, w, attrs, f"anomalia_{var}", ("time",), {"time": tempo}, suavizar, resolucao)


# ----------------------------------------------------------------------------- tendência
def _empates(xs):
    """Σ t(t−1)(2t+5) dos grupos de valores empatados de cada coluna de xs (já ordenado)."""
    igual = xs[1:] == xs[:-1]
    termo = np.zeros(xs.shape[1:])
    corrida = np.zeros(xs.shape[1:])
    for k in range(igual.shape[0]):
        fim = ~igual[k] & (corrida > 0)
        t = corrida + 1
        termo += np.where(fim, t * (t - 1) * (2 * t + 5), 0)
        corrida = np.where(igual[k], corrida + 1, 0)
    t = corrida + 1
    termo += np.where(corrida > 0, t * (t - 1) * (2 * t + 5), 0)
    return termo


def mann_kendall(x, t=None, alfa: float = 0.05) -> dict:
    """Teste de Mann-Kendall e declividade de Sen em cada coluna de x (n, ...), ao longo do eixo 0.

    t: tempos (padrão 0, 1, ..., n−1). Colunas com algum NaN dão NaN.
    Devolve dict de arrays: n, S, var_S, z, p (bilateral), tau, sen (declividade por unidade de t),
    intercepto (mediana(x) − sen × mediana(t)), sen_inf e sen_sup (IC 1−alfa).
    Var(S) com correção para empates; z com correção de continuidade (como pymannkendall).
    """
    x = np.asarray(x, "float64")
    forma = x.shape[1:]
    x = x.reshape(x.shape[0], -1)
    n, m = x.shape
    t = np.arange(n, dtype="float64") if t is None else np.asarray(t, "float64")
    ok = np.isfinite(x).all(0)
    S = np.zeros(m)
    for i in range(n - 1):
        S += np.sign(x[i + 1:] - x[i]).sum(0)
    var = (n * (n - 1) * (2 * n + 5) - _empates(np.sort(x, 0))) / 18
    with np.errstate(invalid="ignore", divide="ignore"):
        z = np.where(S > 0, (S - 1) / np.sqrt(var), np.where(S < 0, (S + 1) / np.sqrt(var), 0.0))
    p = np.array([math.erfc(abs(v) / math.sqrt(2)) if np.isfinite(v) else np.nan for v in z])
    tau = S / (n * (n - 1) / 2)

    ii, jj = np.triu_indices(n, 1)
    dt = (t[jj] - t[ii])[:, None]
    N = len(ii)
    c = NormalDist().inv_cdf(1 - alfa / 2) * np.sqrt(var)
    k1 = np.clip(np.round((N - c) / 2).astype("float64"), 1, N)
    k2 = np.clip(np.round((N + c) / 2 + 1).astype("float64"), 1, N)
    sen, lo, hi = (np.full(m, np.nan) for _ in range(3))
    passo = max(1, int(2e7 // max(N, 1)))
    for a in range(0, m, passo):
        b = min(a + passo, m)
        sl = np.sort((x[jj, a:b] - x[ii, a:b]) / dt, 0)
        sen[a:b] = np.median(sl, 0)
        col = np.arange(b - a)
        ok1, ok2 = np.isfinite(k1[a:b]), np.isfinite(k2[a:b])
        lo[a:b] = np.where(ok1, sl[np.nan_to_num(k1[a:b] - 1).astype(int), col], np.nan)
        hi[a:b] = np.where(ok2, sl[np.nan_to_num(k2[a:b] - 1).astype(int), col], np.nan)
    inter = np.median(x, 0) - sen * np.median(t)
    out = dict(n=np.full(m, n), S=S, var_S=var, z=z, p=p, tau=tau, sen=sen, intercepto=inter,
               sen_inf=lo, sen_sup=hi)
    return {k: np.where(ok, v, np.nan).reshape(forma) if k != "n" else v.reshape(forma) for k, v in out.items()}


def tendencia(variavel: str, inicio: str, fim: str, lat: float | None = None, lon: float | None = None, *,
              area: str | None = None, codigo=None, uf: str | None = None, escala: str = "anual",
              agregacao: str | None = None, alfa: float = 0.05, apenas_significativa: bool = False,
              interpolar: bool = False, suavizar: bool = True, resolucao: float | None = None):
    """Tendência pelo teste de Mann-Kendall e declividade de Sen (por década).

    A série de cada período do ano é testada separadamente: com escala='anual', uma tendência;
    com 'mensal', uma para cada mês (a tendência de janeiro, de fevereiro, ...).

    alfa                  nível do teste (padrão 0,05 = 95% de confiança).
    apenas_significativa  True põe NaN onde p > alfa (como no MapBiomas Atmosfera).

    Ponto → DataFrame (índice 'periodo') com n, tau, S, z, p_valor, tendencia (unidade/década),
            ic_inf, ic_sup (IC da declividade) e significativa.
    Mapa  → Dataset com tendencia, p_valor e tau (2D com escala anual; senão com eixo periodo).
            attrs/coords tendencia_area e p_valor_area: teste aplicado à série da média da área.
    """
    var = api._var(variavel)
    t0, t1 = api._datas(inicio, fim)
    escala = _escala_clima(escala)
    if escala == "diario":
        raise ValueError("tendencia usa escala semanal, decendial, mensal ou anual")
    agg = agregacao or esc.agregacao_padrao(var)
    A = _onde(lat, lon, area, codigo, uf)
    u = f"{api._unidade(var, agg)} década-1"
    meta = dict(variavel=var, escala=escala, agregacao=agg, inicio=str(t0.date()), fim=str(t1.date()),
                alfa=alfa, metodo="Mann-Kendall + declividade de Sen")

    if A is None:
        s = api.ponto(lat, lon, inicio, fim, var, interpolar, escala, {var: agg})[var]
        tab = s.attrs["periodos"]
        linhas = {}
        for p, g in s.groupby(tab["periodo"].values):
            r = mann_kendall(g.values[:, None], g.index.year.values, alfa)
            r = {k: float(v[0]) for k, v in r.items()}
            linhas[p] = dict(n=int(r["n"]), tau=r["tau"], S=r["S"], z=r["z"], p_valor=r["p"],
                             tendencia=10 * r["sen"], ic_inf=10 * r["sen_inf"], ic_sup=10 * r["sen_sup"],
                             significativa=r["p"] <= alfa)
        df = pd.DataFrame(linhas).T
        df.index.name = "periodo"
        df = df.astype({"n": int, "significativa": bool} | {c: float for c in df.columns
                                                              if c not in ("n", "significativa")})
        if apenas_significativa:
            df.loc[~df.significativa, ["tendencia", "ic_inf", "ic_sup"]] = np.nan
        df.attrs.update(meta | dict(lat=lat, lon=lon, units=u, fonte="BR-DWGD", citacao=config.CITACAO))
        return df

    w = api.Janela.da_area(A)
    tempo, x, tab = api._grosso(var, t0, t1, w, agg, escala)
    media_area = api._media_area(x, A, w)
    pers = np.unique(tab["periodo"].values)
    campos = {k: [] for k in ("tendencia", "p_valor", "tau")}
    area_t, area_p = [], []
    for p in pers:
        sel = (tab["periodo"].values == p)
        anos = tab["ano"].values[sel]
        r = mann_kendall(x[sel], anos, alfa)
        tend = 10 * r["sen"]
        if apenas_significativa:
            tend = np.where(r["p"] <= alfa, tend, np.nan)
        campos["tendencia"].append(tend)
        campos["p_valor"].append(r["p"])
        campos["tau"].append(r["tau"])
        ra = mann_kendall(media_area[sel][:, None], anos, alfa)
        area_t.append(10 * float(ra["sen"][0]))
        area_p.append(float(ra["p"][0]))
    nome = config.VARIAVEIS[var]["nome"]
    base = meta | api._attrs_area(A, t0, t1)
    specs = {"tendencia": dict(nome=f"tendência de {nome}", units=u, rotulo=f"Tendência de {nome}",
                               divergente=1, cmap="BrBG" if var in ("pr", "RH") else "RdBu_r"),
             "p_valor": dict(nome="p-valor (Mann-Kendall)", units="", rotulo="p-valor", cmap="viridis_r"),
             "tau": dict(nome="tau de Kendall", units="", rotulo="τ de Kendall", divergente=1, cmap="RdBu_r")}
    dados = {}
    for k, lista in campos.items():
        arr = np.stack(lista)
        attrs = base | specs[k] | {"variavel": var}
        if len(pers) == 1:
            dados[k] = api._saida(arr[0], A, w, attrs, k, suavizar=suavizar, resolucao=resolucao, media=False)
        else:
            dados[k] = api._saida(arr, A, w, attrs, k, ("periodo",), {"periodo": pers}, suavizar, resolucao,
                                  media=False)
    ds = xr.Dataset(dados, attrs=base | {"units": u})
    if len(pers) == 1:
        ds.attrs.update(tendencia_area=area_t[0], p_valor_area=area_p[0])
    else:
        ds.coords["tendencia_area"] = ("periodo", np.array(area_t))
        ds.coords["p_valor_area"] = ("periodo", np.array(area_p))
    return ds
