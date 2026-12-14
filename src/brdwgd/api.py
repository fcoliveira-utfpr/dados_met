"""Funções públicas: ponto(), mapa(), serie_area()."""
from __future__ import annotations

import warnings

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


def _janela_anual(var, t0, t1, i0, i1, j0, j1):
    """Gerador de (datas, cubo float32 (t, ny, nx)) ano a ano dentro da janela de células."""
    for ano in range(t0.year, t1.year + 1):
        da = _abrir(download.arquivo(config.tag_anual(var), f"{var}_{ano}.nc"), var)
        da = da.sel(time=slice(max(t0, pd.Timestamp(f"{ano}-01-01")),
                               min(t1, pd.Timestamp(f"{ano}-12-31")))).isel(
            lat=slice(i0, i1), lon=slice(j0, j1))
        yield pd.DatetimeIndex(da.time.values), _decodificar(da)
        da.close()


# ----------------------------------------------------------------------------- ponto
def ponto(lat: float, lon: float, inicio: str = f"{config.ANO_INI}-01-01",
          fim: str = f"{config.ANO_FIM}-12-31", variaveis=None, interpolar: bool = False,
          escala: str = "diario", agregacao=None, incompletos: bool = False) -> pd.DataFrame:
    """Série num ponto, diária ou agregada (semanal, decendial, mensal).

    lat, lon     graus decimais (WGS84/SIRGAS).
    variaveis    lista entre pr, Tmax, Tmin, Rs, RH, u2, ET (padrão: todas).
    interpolar   False = valor da célula de 0,1° que contém o ponto (dado original);
                 True  = interpolação bilinear entre os 4 centros vizinhos.
    escala       'diario', 'semanal', 'decendial' ou 'mensal' (ver brdwgd.escala).
    agregacao    dentro de cada período: None = soma para pr/ET e média para as demais;
                 'soma' | 'media' | 'max' | 'min'; ou dict {variável: agregação}.
    incompletos  True mantém os períodos cortados pelo início/fim pedidos.

    Baixa só o(s) tile(s) de ~2°×2° necessários (série 1961–2025 inteira, guardada em cache).
    """
    t0, t1 = _datas(inicio, fim)
    if isinstance(variaveis, str):
        variaveis = [variaveis]
    variaveis = [_var(v) for v in (variaveis or list(config.VARIAVEIS))]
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
                      f"a {d[k] * 111:.0f} km", stacklevel=2)
        i, j = int(ii[k]), int(jj[k])
    i0, i1 = max(i - 1, 0), min(i + 2, config.ALTURA)
    j0, j1 = max(j - 1, 0), min(j + 2, config.LARGURA)
    celulas = [(i, j)] if not interpolar else [(a, b) for a in range(i0, i1) for b in range(j0, j1)]

    colunas, datas = {}, None
    for var in variaveis:
        cubo = {}
        for r, c in sorted({(a // config.TILE, b // config.TILE) for a, b in celulas}):
            da = _abrir(download.arquivo(config.tag_tiles(var), f"{var}_r{r:02d}_c{c:02d}.nc"), var)
            da = da.sel(time=slice(t0, t1))
            datas = pd.DatetimeIndex(da.time.values)
            for a, b in celulas:
                if a // config.TILE == r and b // config.TILE == c:
                    cubo[(a, b)] = _decodificar(da.isel(lat=a - r * config.TILE, lon=b - c * config.TILE))
            da.close()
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


# ----------------------------------------------------------------------------- mapa
def _meses_inteiros(t0, t1):
    return t0.day == 1 and (t1 + pd.Timedelta(days=1)).day == 1


def _agregar_mensal(var, t0, t1, agregacao, i0, i1, j0, j1):
    da = _abrir(download.arquivo(config.TAG_MENSAL, f"{var}_mensal.nc"), var)
    da = da.sel(time=slice(t0, t1)).isel(lat=slice(i0, i1), lon=slice(j0, j1))
    m = _decodificar(da)
    dias = np.asarray(pd.DatetimeIndex(da.time.values).days_in_month, "float32")[:, None, None]
    da.close()
    total = m.sum(0) if config.VARIAVEIS[var]["agg_mensal"] == "soma" else (m * dias).sum(0)
    return total if agregacao == "soma" else total / dias.sum()


def _agregar_diario(var, t0, t1, agregacao, i0, i1, j0, j1):
    acc, n = None, 0
    for _, v in _janela_anual(var, t0, t1, i0, i1, j0, j1):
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


def _resolucao_auto(bbox):
    ext = max(bbox[2] - bbox[0], bbox[3] - bbox[1])
    return float(np.clip(round(ext / 800, 4), 0.002, 0.05))


def _unidade(var, agregacao):
    u = config.VARIAVEIS[var]["units"]
    if var in ("pr", "ET") and agregacao == "media":
        return f"{u} dia-1"
    return u


def mapa(variavel: str, inicio: str, fim: str, area: str = "brasil", codigo=None, uf: str | None = None,
         agregacao: str | None = "padrao", suavizar: bool = True, resolucao: float | None = None,
         escala: str | None = None, incompletos: bool = False) -> xr.DataArray:
    """Mapa de uma variável num período, recortado por município, estado ou Brasil.

    variavel    pr, Tmax, Tmin, Rs, RH, u2 ou ET.
    inicio, fim 'AAAA-MM-DD' (inclusive).
    area        'municipio', 'estado' ou 'brasil'.
    codigo      município: código IBGE (4108403) ou nome ('Francisco Beltrão', com uf= se ambíguo);
                estado: sigla ('PR'), código (41) ou nome.
    agregacao   'soma', 'media', 'max', 'min' dos valores diários no período; 'padrao' = soma para
                pr/ET e média para as demais; None = cubo diário (time, lat, lon).
    escala      None = um mapa do período todo. 'semanal', 'decendial', 'mensal' ou 'diario' =
                cubo (time, lat, lon) com um mapa por período, agregado com `agregacao`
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
    if agregacao == "padrao" or (agregacao is None and escala is not None):
        agregacao = esc.agregacao_padrao(var) if escala is None or esc._escala(escala) != "diario" else None
    if agregacao is not None and agregacao not in AGREGACOES:
        raise ValueError(f"agregacao deve ser uma de {AGREGACOES}, 'padrao' ou None")
    if escala is not None and esc._escala(escala) == "diario":
        escala, agregacao = None, None
    A = areas.area(area, codigo, uf)
    validos = areas.mascara_validos()
    latc, lonc = coords()
    i0, i1 = max(A.i.min() - 1, 0), min(A.i.max() + 2, config.ALTURA)
    j0, j1 = max(A.j.min() - 1, 0), min(A.j.max() + 2, config.LARGURA)
    lat_w, lon_w = latc[i0:i1], lonc[j0:j1]

    if escala is not None:
        partes = [esc.agregar_array(d, v, escala, agregacao, incompletos)
                  for d, v in _janela_anual(var, t0, t1, i0, i1, j0, j1)]
        tempo = pd.DatetimeIndex(np.concatenate([p[0]["inicio"].values for p in partes]))
        grosso = np.concatenate([p[1] for p in partes]).astype("float32")
        if len(tempo) == 0:
            raise ValueError("nenhum período completo no intervalo; use incompletos=True")
    elif agregacao is None:
        partes = list(_janela_anual(var, t0, t1, i0, i1, j0, j1))
        tempo = pd.DatetimeIndex(np.concatenate([p[0] for p in partes]))
        grosso = np.concatenate([p[1] for p in partes])
    else:
        tempo = None
        usa_mensal = agregacao in ("soma", "media") and _meses_inteiros(t0, t1)
        f = _agregar_mensal if usa_mensal else _agregar_diario
        grosso = f(var, t0, t1, agregacao, i0, i1, j0, j1)

    # média da área ponderada (fração da célula × cos lat)
    w = A.frac * np.cos(np.radians(latc[A.i]))
    vals = grosso[..., A.i - i0, A.j - j0]
    ok = np.isfinite(vals)
    media_area = (np.where(ok, vals, 0) * w).sum(-1) / np.where(ok, w, 0).sum(-1)

    attrs = dict(variavel=var, nome=config.VARIAVEIS[var]["nome"], units=_unidade(var, agregacao),
                 agregacao=str(agregacao), escala=str(escala or "periodo"), inicio=str(t0.date()), fim=str(t1.date()), area=A.tipo,
                 codigo=str(A.codigo), nome_area=A.nome, suavizado=int(suavizar),
                 fonte="BR-DWGD", citacao=config.CITACAO)
    if np.ndim(media_area) == 0:
        attrs["media_area"] = float(media_area)
    dims_t = ("time",) if tempo is not None else ()
    coords_t = {"time": tempo} if tempo is not None else {}

    if not suavizar:
        dentro = np.zeros((i1 - i0, j1 - j0), bool)
        dentro[A.i - i0, A.j - j0] = True
        out = np.where(dentro, grosso, np.nan).astype("float32")
        da = xr.DataArray(out, dims=dims_t + ("lat", "lon"), coords={**coords_t, "lat": lat_w, "lon": lon_w},
                          name=var, attrs=attrs | {"resolucao": config.DX})
    else:
        res = resolucao or _resolucao_auto(A.bbox)
        lon_min, lat_min, lon_max, lat_max = A.bbox
        lat_f = np.arange(lat_max - res / 2, lat_min, -res)
        lon_f = np.arange(lon_min + res / 2, lon_max, res)
        la, lo = np.meshgrid(lat_f, lon_f, indexing="ij")
        shapely.prepare(A.geometria)
        dentro = shapely.contains_xy(A.geometria, lo, la)
        if tempo is not None and len(tempo) * dentro.sum() > 2.5e8:
            raise MemoryError("cubo diário suavizado muito grande; use agregacao, um período menor, "
                              "uma resolução maior ou suavizar=False")
        ok_c = validos[i0:i1, j0:j1] & np.isfinite(grosso if tempo is None else grosso[0])
        b = Bilinear(lat_w, lon_w, ok_c, la[dentro], lo[dentro])
        fino = np.full(grosso.shape[:-2] + la.shape, np.nan, "float32")
        fino[..., dentro] = b(np.nan_to_num(grosso))
        da = xr.DataArray(fino, dims=dims_t + ("lat", "lon"), coords={**coords_t, "lat": lat_f, "lon": lon_f},
                          name=var, attrs=attrs | {"resolucao": res})
    if tempo is not None:
        da.coords["media_area"] = ("time", np.asarray(media_area, "float32"))
    return da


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
