"""Funções públicas: ponto(), mapa(), serie_area().

As partes internas (_grosso, _media_area, _saida) também são usadas por clima.py e extremos.py:
_grosso lê a grade de 0,1° na janela da área, _media_area faz a média ponderada da área e _saida
recorta e suaviza qualquer campo (..., lat, lon) da janela.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
import pandas as pd
import shapely
import xarray as xr

from . import areas, config, download, escala as esc
from .grade import Bilinear, coords, indice

AGREGACOES = esc.AGREGACOES


# ----------------------------------------------------------------------------- leitura
def _decodificar(da: xr.DataArray) -> np.ndarray:
    """Valores brutos (int16/uint8) → float32 com NaN, usando os atributos do próprio arquivo."""
    bruto = da.values
    fill = da.attrs.get("_FillValue", da.encoding.get("_FillValue"))
    v = bruto.astype("float32") * np.float32(da.attrs["scale_factor"]) + np.float32(da.attrs["add_offset"])
    if fill is not None:
        v[bruto == fill] = np.nan
    return v


def _abrir(caminho, var) -> xr.DataArray:
    ds = xr.open_dataset(caminho, engine="h5netcdf", mask_and_scale=False)
    return ds[var]


def _datas(inicio, fim):
    t0, t1 = pd.Timestamp(inicio), pd.Timestamp(fim)
    if t1 < t0:
        raise ValueError("fim antes do início")
    lim0, lim1 = pd.Timestamp(f"{config.ANO_INI}-01-01"), pd.Timestamp(f"{config.ANO_FIM}-12-31")
    if t0 < lim0 or t1 > lim1:
        raise ValueError(f"período fora de {lim0.date()} – {lim1.date()}")
    return t0, t1


def _var(v):
    if v not in config.VARIAVEIS:
        raise ValueError(f"variável {v!r} inválida; use uma de {list(config.VARIAVEIS)}")
    return v


def _partes(var):
    """Variáveis lidas do disco para `var` (Tmed = média de Tmax e Tmin)."""
    return config.VARIAVEIS[var].get("derivada", (var,))


def _janela_anual(var, t0, t1, i0, i1, j0, j1):
    """Gerador de (datas, cubo float32 (t, ny, nx)) ano a ano dentro da janela de células."""
    for ano in range(t0.year, t1.year + 1):
        a, b = max(t0, pd.Timestamp(f"{ano}-01-01")), min(t1, pd.Timestamp(f"{ano}-12-31"))
        soma = None
        for p in _partes(var):
            da = _abrir(download.arquivo(config.tag_anual(p), f"{p}_{ano}.nc"), p)
            da = da.sel(time=slice(a, b)).isel(lat=slice(i0, i1), lon=slice(j0, j1))
            datas, v = pd.DatetimeIndex(da.time.values), _decodificar(da)
            da.close()
            soma = v if soma is None else soma + v
        yield datas, soma / len(_partes(var))


def _cubo_mensal(var, t0, t1, i0, i1, j0, j1):
    """(meses, total do mês (n, ny, nx), dias de cada mês) pelo arquivo mensal pré-agregado.

    total = soma dos valores diários no mês (para variáveis de média: média × dias)."""
    tot = None
    for p in _partes(var):
        da = _abrir(download.arquivo(config.TAG_MENSAL, f"{p}_mensal.nc"), p)
        da = da.sel(time=slice(t0, t1)).isel(lat=slice(i0, i1), lon=slice(j0, j1))
        meses = pd.DatetimeIndex(da.time.values)
        m = _decodificar(da)
        da.close()
        dias = np.asarray(meses.days_in_month, "float32")
        if config.VARIAVEIS[p]["agg_mensal"] != "soma":
            m = m * dias[:, None, None]
        tot = m if tot is None else tot + m
    return meses, tot / len(_partes(var)), dias


# ----------------------------------------------------------------------------- ponto
def _celulas_ponto(var, celulas, t0, t1):
    """{(i, j): série float32} e as datas, lendo os tiles de 2°×2° (série completa em cache)."""
    cubo, datas = {}, None
    for p in _partes(var):
        for r, c in sorted({(a // config.TILE, b // config.TILE) for a, b in celulas}):
            da = _abrir(download.arquivo(config.tag_tiles(p), f"{p}_r{r:02d}_c{c:02d}.nc"), p)
            da = da.sel(time=slice(t0, t1))
            datas = pd.DatetimeIndex(da.time.values)
            for a, b in celulas:
                if a // config.TILE == r and b // config.TILE == c:
                    v = _decodificar(da.isel(lat=a - r * config.TILE, lon=b - c * config.TILE))
                    cubo[(a, b)] = v if (a, b) not in cubo else cubo[(a, b)] + v
            da.close()
    n = len(_partes(var))
    return {k: v / n for k, v in cubo.items()}, datas


def _celula_valida(lat, lon):
    """(i, j) da célula do ponto, ou da célula com dado mais próxima (até 0,25°)."""
    validos = areas.mascara_validos()
    latc, lonc = coords()
    i, j = indice(lat, lon)
    if not validos[i, j]:
        ii, jj = np.nonzero(validos)
        d = np.hypot(latc[ii] - lat, lonc[jj] - lon)
        k = d.argmin()
        if d[k] > 0.25:
            raise ValueError(f"ponto ({lat}, {lon}) sem dado no BR-DWGD (fora do Brasil/mar)")
        warnings.warn(f"célula do ponto sem dado; usando a mais próxima ({latc[ii[k]]}, {lonc[jj[k]]}), "
                      f"a {d[k] * 111:.0f} km", stacklevel=3)
        i, j = int(ii[k]), int(jj[k])
    return i, j


def ponto(lat: float, lon: float, inicio: str = f"{config.ANO_INI}-01-01",
          fim: str = f"{config.ANO_FIM}-12-31", variaveis=None, interpolar: bool = False,
          escala: str = "diario", agregacao=None, incompletos: bool = False) -> pd.DataFrame:
    """Série num ponto, diária ou agregada (semanal, decendial, mensal, anual).

    lat, lon     graus decimais (WGS84/SIRGAS).
    variaveis    lista entre pr, Tmax, Tmin, Tmed, Rs, RH, u2, ET (padrão: as 7 originais).
                 Tmed = (Tmax + Tmin) / 2.
    interpolar   False = valor da célula de 0,1° que contém o ponto (dado original);
                 True  = interpolação bilinear entre os 4 centros vizinhos.
    escala       'diario', 'semanal', 'decendial', 'mensal' ou 'anual' (ver brdwgd.escala).
    agregacao    dentro de cada período: None = soma para pr/ET e média para as demais;
                 'soma' | 'media' | 'max' | 'min'; ou dict {variável: agregação}.
    incompletos  True mantém os períodos cortados pelo início/fim pedidos.

    Baixa só o(s) tile(s) de ~2°×2° necessários (série 1961–2025 inteira, guardada em cache).
    """
    t0, t1 = _datas(inicio, fim)
    if isinstance(variaveis, str):
        variaveis = [variaveis]
    variaveis = [_var(v) for v in (variaveis or [v for v in config.VARIAVEIS if v != "Tmed"])]
    validos = areas.mascara_validos()
    latc, lonc = coords()
    i, j = _celula_valida(lat, lon)
    i0, i1 = max(i - 1, 0), min(i + 2, config.ALTURA)
    j0, j1 = max(j - 1, 0), min(j + 2, config.LARGURA)
    celulas = [(i, j)] if not interpolar else [(a, b) for a in range(i0, i1) for b in range(j0, j1)]

    colunas, datas = {}, None
    for var in variaveis:
        cubo, datas = _celulas_ponto(var, celulas, t0, t1)
        if not interpolar:
            colunas[var] = cubo[(i, j)]
        else:
            arr = np.stack([np.stack([cubo[(a, b)] for b in range(j0, j1)], -1) for a in range(i0, i1)], -2)
            ok = validos[i0:i1, j0:j1] & np.isfinite(arr).all(0)
            b = Bilinear(latc[i0:i1], lonc[j0:j1], ok, np.array([lat]), np.array([lon]))
            colunas[var] = b(np.nan_to_num(arr))[:, 0]
    df = pd.DataFrame(colunas, index=pd.Index(datas, name="data"))
    df.attrs.update(lat=lat, lon=lon, lat_celula=float(latc[i]), lon_celula=float(lonc[j]),
                    interpolado=interpolar, fonte="BR-DWGD", citacao=config.CITACAO)
    return esc.agregar(df, escala, agregacao, incompletos)


# ----------------------------------------------------------------------------- partes do mapa
@dataclass
class Janela:
    """Retângulo de células (i0:i1, j0:j1) que cobre a área, com 1 célula de folga."""
    i0: int
    i1: int
    j0: int
    j1: int

    @classmethod
    def da_area(cls, A):
        return cls(max(A.i.min() - 1, 0), min(A.i.max() + 2, config.ALTURA),
                   max(A.j.min() - 1, 0), min(A.j.max() + 2, config.LARGURA))

    @property
    def fatia(self):
        return self.i0, self.i1, self.j0, self.j1

    @property
    def forma(self):
        return self.i1 - self.i0, self.j1 - self.j0


def _meses_inteiros(t0, t1):
    return t0.day == 1 and (t1 + pd.Timedelta(days=1)).day == 1


def _alinhar(t0, t1, escala):
    """Maior intervalo dentro de [t0, t1] formado só por meses (ou anos) inteiros."""
    if escala == "mensal":
        a = t0 if t0.day == 1 else t0 + pd.offsets.MonthBegin(1)
        b = t1 if (t1 + pd.Timedelta(days=1)).day == 1 else t1 - pd.offsets.MonthEnd(1)
    else:
        a = t0 if (t0.month, t0.day) == (1, 1) else pd.Timestamp(t0.year + 1, 1, 1)
        b = t1 if (t1.month, t1.day) == (12, 31) else pd.Timestamp(t1.year - 1, 12, 31)
    return a, b


def _escala_mensal(var, t0, t1, w, escala, agregacao):
    """Escala mensal ou anual (soma/média) pelo arquivo mensal: (tabela de períodos, cubo)."""
    meses, tot, dias = _cubo_mensal(var, t0, t1, *w.fatia)
    if escala == "anual":
        anos = meses.year.values
        corte = np.r_[0, np.flatnonzero(anos[1:] != anos[:-1]) + 1]
        tot, dias = np.add.reduceat(tot, corte, axis=0), np.add.reduceat(dias, corte)
        inicio = pd.DatetimeIndex([pd.Timestamp(int(a), 1, 1) for a in anos[corte]])
        tab = pd.DataFrame({"ano": anos[corte], "periodo": 1, "inicio": inicio,
                            "n_dias": np.where(inicio.is_leap_year, 366, 365), "n_obs": dias.astype(int)})
    else:
        tab = pd.DataFrame({"ano": meses.year, "periodo": meses.month, "inicio": meses,
                            "n_dias": dias.astype(int), "n_obs": dias.astype(int)})
    out = tot if agregacao == "soma" else tot / dias[:, None, None]
    return tab, out.astype("float32")


def _agregar_periodo(var, t0, t1, agregacao, w):
    """Um único campo (ny, nx) com a agregação dos dias de [t0, t1]."""
    if agregacao in ("soma", "media") and _meses_inteiros(t0, t1):
        _, tot, dias = _cubo_mensal(var, t0, t1, *w.fatia)
        tot = tot.sum(0)
        return tot if agregacao == "soma" else tot / dias.sum()
    acc, n = None, 0
    for _, v in _janela_anual(var, t0, t1, *w.fatia):
        if agregacao in ("soma", "media"):
            parte = v.sum(0)
        elif agregacao == "max":
            parte = v.max(0)
        else:
            parte = v.min(0)
        n += v.shape[0]
        if acc is None:
            acc = parte
        elif agregacao in ("soma", "media"):
            acc = acc + parte
        else:
            acc = np.fmax(acc, parte) if agregacao == "max" else np.fmin(acc, parte)
    return acc / n if agregacao == "media" else acc


def _normalizar_agregacao(var, agregacao, escala):
    """Resolve 'padrao'/None e escala='diario' → (agregacao, escala)."""
    if escala is not None and esc._escala(escala) == "diario":
        return None, None
    if escala is not None:
        escala = esc._escala(escala)
    if agregacao == "padrao" or (agregacao is None and escala is not None):
        agregacao = esc.agregacao_padrao(var)
    if agregacao is not None and agregacao not in AGREGACOES:
        raise ValueError(f"agregacao deve ser uma de {AGREGACOES}, 'padrao' ou None")
    return agregacao, escala


def _grosso(var, t0, t1, w: Janela, agregacao, escala, incompletos=False):
    """Campo na grade de 0,1° da janela: (tempo ou None, array, tabela dos períodos ou None).

    escala None + agregacao → 2D; escala None + agregacao None → cubo diário;
    escala → cubo (períodos, ny, nx). Mensal/anual com soma ou média usam o arquivo mensal.
    """
    if escala is not None:
        if escala in ("mensal", "anual") and agregacao in ("soma", "media"):
            a, b = (t0, t1) if incompletos else _alinhar(t0, t1, escala)
            if _meses_inteiros(a, b) and a <= b:
                tab, out = _escala_mensal(var, a, b, w, escala, agregacao)
                if not incompletos or (tab["n_obs"] == tab["n_dias"]).all():
                    return pd.DatetimeIndex(tab["inicio"].values), out, tab
        partes = [esc.agregar_array(d, v, escala, agregacao, incompletos)
                  for d, v in _janela_anual(var, t0, t1, *w.fatia)]
        tab = pd.concat([p[0] for p in partes], ignore_index=True)
        if len(tab) == 0:
            raise ValueError("nenhum período completo no intervalo; use incompletos=True")
        return pd.DatetimeIndex(tab["inicio"].values), np.concatenate([p[1] for p in partes]).astype("float32"), tab
    if agregacao is None:
        partes = list(_janela_anual(var, t0, t1, *w.fatia))
        return pd.DatetimeIndex(np.concatenate([p[0] for p in partes])), np.concatenate([p[1] for p in partes]), None
    return None, _agregar_periodo(var, t0, t1, agregacao, w), None


def _media_area(grosso, A, w: Janela):
    """Média ponderada (fração da célula × cos lat) do campo na área, para cada fatia inicial."""
    latc, _ = coords()
    peso = A.frac * np.cos(np.radians(latc[A.i]))
    vals = np.asarray(grosso)[..., A.i - w.i0, A.j - w.j0]
    ok = np.isfinite(vals)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (np.where(ok, vals, 0) * peso).sum(-1) / np.where(ok, peso, 0).sum(-1)


def _resolucao_auto(bbox):
    ext = max(bbox[2] - bbox[0], bbox[3] - bbox[1])
    return float(np.clip(round(ext / 800, 4), 0.002, 0.05))


def _unidade(var, agregacao):
    u = config.VARIAVEIS[var]["units"]
    if var in ("pr", "ET") and agregacao == "media":
        return f"{u} dia-1"
    return u


def _saida(grosso, A, w: Janela, attrs: dict, nome: str, dims=(), coords_lead=None,
           suavizar=True, resolucao=None, media=True) -> xr.DataArray:
    """Recorta (e suaviza) um campo (..., ny, nx) da janela e devolve o DataArray.

    dims/coords_lead descrevem os eixos iniciais (por exemplo ("time",)). Com media=True, a média
    da área vai em attrs['media_area'] (2D) ou na coordenada 'media_area' (eixo inicial único).
    """
    coords_lead = coords_lead or {}
    grosso = np.asarray(grosso, "float32")
    validos = areas.mascara_validos()
    latc, lonc = coords()
    lat_w, lon_w = latc[w.i0:w.i1], lonc[w.j0:w.j1]
    attrs = dict(attrs)
    m = _media_area(grosso, A, w) if media else None
    if m is not None and np.ndim(m) == 0:
        attrs["media_area"] = float(m)
    if not suavizar:
        dentro = np.zeros(w.forma, bool)
        dentro[A.i - w.i0, A.j - w.j0] = True
        out = np.where(dentro, grosso, np.nan).astype("float32")
        da = xr.DataArray(out, dims=tuple(dims) + ("lat", "lon"),
                          coords={**coords_lead, "lat": lat_w, "lon": lon_w},
                          name=nome, attrs=attrs | {"suavizado": 0, "resolucao": config.DX})
    else:
        res = resolucao or _resolucao_auto(A.bbox)
        lon_min, lat_min, lon_max, lat_max = A.bbox
        lat_f = np.arange(lat_max - res / 2, lat_min, -res)
        lon_f = np.arange(lon_min + res / 2, lon_max, res)
        la, lo = np.meshgrid(lat_f, lon_f, indexing="ij")
        shapely.prepare(A.geometria)
        dentro = shapely.contains_xy(A.geometria, lo, la)
        n_lead = int(np.prod(grosso.shape[:-2])) if grosso.ndim > 2 else 1
        if n_lead * dentro.sum() > 2.5e8:
            raise MemoryError("cubo suavizado muito grande; use agregacao, um período menor, "
                              "uma resolução maior ou suavizar=False")
        ref = grosso.reshape((-1,) + grosso.shape[-2:])
        ok_c = validos[w.i0:w.i1, w.j0:w.j1] & np.isfinite(ref).any(0)
        b = Bilinear(lat_w, lon_w, ok_c, la[dentro], lo[dentro])
        fino = np.full(grosso.shape[:-2] + la.shape, np.nan, "float32")
        # NaN em parte do tempo (p. ex. duração sem evento) não deve contaminar os vizinhos
        nan = ~np.isfinite(grosso)
        if nan.any() and (nan != nan.reshape((-1,) + nan.shape[-2:])[0]).any():
            num = b(np.where(nan, 0, grosso))
            den = b(np.where(nan, 0, 1).astype("float32"))
            with np.errstate(invalid="ignore", divide="ignore"):
                fino[..., dentro] = np.where(den > 1e-6, num / den, np.nan)
        else:
            fino[..., dentro] = b(np.nan_to_num(grosso))
        da = xr.DataArray(fino, dims=tuple(dims) + ("lat", "lon"),
                          coords={**coords_lead, "lat": lat_f, "lon": lon_f},
                          name=nome, attrs=attrs | {"suavizado": 1, "resolucao": res})
    if m is not None and np.ndim(m) == 1 and len(dims) == 1:
        da.coords["media_area"] = (dims[0], np.asarray(m, "float32"))
    return da


def _attrs_area(A, t0=None, t1=None):
    a = dict(area=A.tipo, codigo=str(A.codigo), nome_area=A.nome, fonte="BR-DWGD", citacao=config.CITACAO)
    if t0 is not None:
        a.update(inicio=str(t0.date()), fim=str(t1.date()))
    return a


# ----------------------------------------------------------------------------- mapa
def mapa(variavel: str, inicio: str, fim: str, area: str = "brasil", codigo=None, uf: str | None = None,
         agregacao: str | None = "padrao", suavizar: bool = True, resolucao: float | None = None,
         escala: str | None = None, incompletos: bool = False) -> xr.DataArray:
    """Mapa de uma variável num período, recortado por município, estado ou Brasil.

    variavel    pr, Tmax, Tmin, Tmed, Rs, RH, u2 ou ET (Tmed = (Tmax + Tmin) / 2).
    inicio, fim 'AAAA-MM-DD' (inclusive).
    area        'municipio', 'estado' ou 'brasil'.
    codigo      município: código IBGE (4108403) ou nome ('Francisco Beltrão', com uf= se ambíguo);
                estado: sigla ('PR'), código (41) ou nome.
    agregacao   'soma', 'media', 'max', 'min' dos valores diários no período; 'padrao' = soma para
                pr/ET e média para as demais; None = cubo diário (time, lat, lon).
    escala      None = um mapa do período todo. 'semanal', 'decendial', 'mensal', 'anual' ou
                'diario' = cubo (time, lat, lon) com um mapa por período, agregado com `agregacao`
                ('padrao' ou None = padrão da variável); time = data de início do período.
    incompletos com escala: True mantém os períodos cortados pelo início/fim pedidos.
    suavizar    True = interpolação bilinear para uma grade fina e recorte pelo contorno do IBGE
                (mapa sem "pixels"); False = células originais de 0,1° que tocam a área.
    resolucao   graus da grade fina (padrão: automático, 0,002° a 0,05° conforme o tamanho da área).

    Devolve xarray.DataArray (lat decrescente); `.values` dá o numpy array. Em `attrs`,
    'media_area' traz a média da área ponderada pela fração de cada célula dentro dela.
    """
    var = _var(variavel)
    t0, t1 = _datas(inicio, fim)
    agregacao, escala = _normalizar_agregacao(var, agregacao, escala)
    A = areas.area(area, codigo, uf)
    w = Janela.da_area(A)
    tempo, grosso, _ = _grosso(var, t0, t1, w, agregacao, escala, incompletos)
    attrs = dict(variavel=var, nome=config.VARIAVEIS[var]["nome"], units=_unidade(var, agregacao),
                 agregacao=str(agregacao), escala=str(escala or "periodo")) | _attrs_area(A, t0, t1)
    dims = ("time",) if tempo is not None else ()
    return _saida(grosso, A, w, attrs, var, dims, {"time": tempo} if tempo is not None else None,
                  suavizar, resolucao)


# ----------------------------------------------------------------------------- série da área
def serie_area(variavel: str, inicio: str, fim: str, area: str = "estado", codigo=None,
               uf: str | None = None, escala: str = "diario", agregacao: str | None = None,
               incompletos: bool = False) -> pd.Series:
    """Série da média da área (município/estado/Brasil), ponderada pela fração de cada célula.

    escala, agregacao e incompletos como em ponto(): a média espacial é feita no dia e depois
    agregada no período.
    """
    var = _var(variavel)
    t0, t1 = _datas(inicio, fim)
    A = areas.area(area, codigo, uf)
    latc, _ = coords()
    i0, i1, j0, j1 = A.i.min(), A.i.max() + 1, A.j.min(), A.j.max() + 1
    w = A.frac * np.cos(np.radians(latc[A.i]))
    partes = []
    for datas, v in _janela_anual(var, t0, t1, i0, i1, j0, j1):
        x = v[:, A.i - i0, A.j - j0]
        ok = np.isfinite(x)
        partes.append(pd.Series((np.where(ok, x, 0) * w).sum(1) / np.where(ok, w, 0).sum(1), index=datas))
    s = pd.concat(partes).rename(var)
    s.index.name = "data"
    s.attrs.update(area=A.nome, units=config.VARIAVEIS[var]["units"], citacao=config.CITACAO)
    return esc.agregar(s, escala, agregacao, incompletos)
