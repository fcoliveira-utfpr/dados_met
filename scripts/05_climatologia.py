"""Release clim-v1: normais 1991–2020 e limiares de ondas de calor/frio, prontos para os mapas.

Arquivos (grade inteira do BR-DWGD, 393 × 391, int16 com scale_factor, NaN fora do Brasil):

    {var}_normal_1991-2020.nc   para pr, Tmax, Tmin, Tmed, Rs, RH, u2, ET:
                                media_{escala} e dp_{escala} (desvio-padrão, n − 1) com
                                escala = semanal (52), decendial (36), mensal (12) e anual (1);
                                agregação padrão (soma para pr/ET, média para as demais).
    Tmax_p90_1991-2020.nc       limiar(dia, lat, lon): percentil 90 de Tmax de cada dia do
    Tmin_p10_1991-2020.nc       calendário (1–365), janela de 5 dias (ver extremos.limiar_percentil).

Tudo é calculado com as próprias funções da biblioteca (clima._normal_grade com usar_pre=False e
extremos.limiar_percentil), então o resultado é o mesmo do cálculo na hora.

Uso:
    python scripts/05_climatologia.py --saida /tmp/clim            # só gera
    python scripts/05_climatologia.py --saida /tmp/clim --subir    # gera e publica em clim-v1
    python scripts/05_climatologia.py --variaveis pr Tmax --so-normais

--limpar apaga os arquivos anuais e tiles que não estavam no cache antes (pico de disco baixo).
"""
from __future__ import annotations

import argparse
import logging
import sys
import time
from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from brdwgd import api, areas, config, download, escala as esc
from brdwgd.clima import _normal_grade
from brdwgd.extremos import limiar_percentil, _tiles

sys.path.insert(0, str(Path(__file__).parent))
log = logging.getLogger("climatologia")
R0, R1 = config.REFERENCIA
JANELA_TOTAL = api.Janela(0, config.ALTURA, 0, config.LARGURA)
DIMS = {"semanal": "semana", "decendial": "decendio", "mensal": "mes", "anual": "ano"}


def _novo_no_cache(tag, nome, antes: set):
    p = config.pasta_cache() / tag / nome
    return p if p not in antes else None


def _empacotar(x: np.ndarray, casas=2):
    """Escolhe scale_factor (potência de 10) que cabe em int16 com até `casas` decimais."""
    m = float(np.nanmax(np.abs(x))) if np.isfinite(x).any() else 1.0
    escala = 10.0 ** -casas
    while m / escala > 32000:
        escala *= 10
    return dict(dtype="int16", scale_factor=escala, add_offset=0.0, _FillValue=np.int16(-32768),
                zlib=True, complevel=5, shuffle=True)


def normais(var, limpar, antes, guardar=()):
    """Média e dp das 4 escalas; semanal e decendial numa só leitura dos anuais."""
    agg = esc.agregacao_padrao(var)
    w = JANELA_TOTAL
    out = {}
    for escala in ("mensal", "anual"):
        _, m, d, _ = _normal_grade(var, config.REFERENCIA, escala, agg, w, usar_pre=False)
        out[escala] = (m, d)
    acc = {e: [np.zeros((n, *w.forma)), np.zeros((n, *w.forma)), np.zeros(n)]
           for e, n in (("semanal", 52), ("decendial", 36))}
    for ano in range(R0, R1 + 1):
        t = time.time()
        for d, v in api._janela_anual(var, pd.Timestamp(ano, 1, 1), pd.Timestamp(ano, 12, 31), *w.fatia):
            for e, (s, s2, n) in acc.items():
                tab, x = esc.agregar_array(d, v, e, agg)
                k = tab["periodo"].values - 1
                x = x.astype("float64")
                s[k] += x
                s2[k] += x * x
                n[k] += 1
        if limpar:
            for p in api._partes(var):
                f = _novo_no_cache(config.tag_anual(p), f"{p}_{ano}.nc", antes)
                if f is not None and p not in guardar:
                    f.unlink(missing_ok=True)
        log.info("%s %d (%.0f s)", var, ano, time.time() - t)
    for e, (s, s2, n) in acc.items():
        nn = n[:, None, None]
        m = s / nn
        dp = np.sqrt(np.maximum(s2 - nn * m ** 2, 0) / (nn - 1))
        out[e] = (m.astype("float32"), dp.astype("float32"))
    return out


def gravar_normais(var, out, pasta: Path) -> Path:
    latc, lonc = api.coords()
    validos = areas.mascara_validos()
    dv, enc = {}, {}
    for e, (m, d) in out.items():
        dim = DIMS[e]
        for nome, x in ((f"media_{e}", m), (f"dp_{e}", d)):
            x = np.where(validos, x, np.nan).astype("float32")
            dv[nome] = xr.DataArray(x, dims=(dim, "lat", "lon"),
                                    attrs=dict(units=api._unidade(var, esc.agregacao_padrao(var)),
                                               long_name=f"{'média' if nome.startswith('media') else 'desvio-padrão'} "
                                                         f"{R0}–{R1} ({e}) de {config.VARIAVEIS[var]['nome']}"))
            enc[nome] = _empacotar(x)
    ds = xr.Dataset(dv, coords={"lat": latc, "lon": lonc,
                                **{DIMS[e]: np.arange(1, out[e][0].shape[0] + 1) for e in out}})
    ds.attrs = dict(title=f"BR-DWGD {var}: normal climatológica {R0}–{R1}", Conventions="CF-1.8",
                    agregacao=esc.agregacao_padrao(var), references=config.CITACAO,
                    history="scripts/05_climatologia.py (fcoliveira-utfpr/dados_met)")
    arq = pasta / f"{var}_normal_{R0}-{R1}.nc"
    ds.to_netcdf(arq, engine="h5netcdf", encoding=enc)
    return arq


def limiares(var, pct, pasta: Path, limpar, antes) -> Path:
    """Percentil de cada dia do calendário, tile a tile (série completa de cada tile)."""
    validos = areas.mascara_validos()
    w = JANELA_TOTAL
    lim = np.full((365, *w.forma), np.nan, "float32")
    ta, tb = pd.Timestamp(R0, 1, 1) - pd.Timedelta(days=2), pd.Timestamp(R1, 12, 31) + pd.Timedelta(days=2)
    tiles = list(_tiles(w, validos))
    for k, (r, c, a0, a1, b0, b1) in enumerate(tiles):
        nome = f"{var}_r{r:02d}_c{c:02d}.nc"
        da = api._abrir(download.arquivo(config.tag_tiles(var), nome, verboso=False), var).sel(time=slice(ta, tb))
        x = api._decodificar(da)
        datas = pd.DatetimeIndex(da.time.values)
        da.close()
        sub = validos[a0:a1, b0:b1]
        ii, jj = np.nonzero(sub)
        L = limiar_percentil(datas, x[:, ii, jj], config.REFERENCIA, pct, 5)
        lim[:, ii + a0, jj + b0] = L
        if limpar:
            f = _novo_no_cache(config.tag_tiles(var), nome, antes)
            if f is not None:
                f.unlink(missing_ok=True)
        if k % 20 == 0:
            log.info("%s p%d: tile %d/%d", var, pct, k + 1, len(tiles))
    latc, lonc = api.coords()
    ds = xr.Dataset({"limiar": xr.DataArray(lim, dims=("dia", "lat", "lon"),
                                            attrs=dict(units="degC", long_name=f"percentil {pct} de {var} "
                                                       f"do dia do calendário, {R0}–{R1}, janela de 5 dias"))},
                    coords={"dia": np.arange(1, 366), "lat": latc, "lon": lonc})
    ds.attrs = dict(title=f"BR-DWGD {var}: percentil {pct} diário {R0}–{R1}", Conventions="CF-1.8",
                    comentario="dia = dia do ano sem 29/fev (29/fev usa o limiar de 28/fev)",
                    references=config.CITACAO, history="scripts/05_climatologia.py (fcoliveira-utfpr/dados_met)")
    arq = pasta / f"{var}_p{pct}_{R0}-{R1}.nc"
    ds.to_netcdf(arq, engine="h5netcdf", encoding={"limiar": dict(dtype="int16", scale_factor=0.01, add_offset=0.0,
                                                                  _FillValue=np.int16(-32768), zlib=True,
                                                                  complevel=5, shuffle=True)})
    return arq


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--saida", type=Path, required=True)
    ap.add_argument("--variaveis", nargs="+", default=list(config.VARIAVEIS))
    ap.add_argument("--so-normais", action="store_true")
    ap.add_argument("--so-limiares", action="store_true")
    ap.add_argument("--limpar", action="store_true")
    ap.add_argument("--subir", action="store_true")
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", datefmt="%H:%M:%S")
    a.saida.mkdir(parents=True, exist_ok=True)
    antes = set(config.pasta_cache().rglob("*.nc"))
    arquivos = []
    if not a.so_limiares:
        ordem = [v for v in ("pr", "Tmax", "Tmin", "Tmed", "Rs", "RH", "u2", "ET") if v in a.variaveis]
        for v in ordem:
            arq = a.saida / f"{v}_normal_{R0}-{R1}.nc"
            # Tmax/Tmin ficam no cache até a Tmed (que os lê de novo) ser calculada
            guardar = ("Tmax", "Tmin") if v in ("Tmax", "Tmin") and "Tmed" in ordem else ()
            if not arq.exists():
                arq = gravar_normais(v, normais(v, a.limpar, antes, guardar), a.saida)
            log.info("%s (%.1f MB)", arq.name, arq.stat().st_size / 1e6)
            arquivos.append(arq)
    if not a.so_normais:
        for v, p in (("Tmax", 90), ("Tmin", 10)):
            arq = a.saida / f"{v}_p{p}_{R0}-{R1}.nc"
            if not arq.exists():
                arq = limiares(v, p, a.saida, a.limpar, antes)
            log.info("%s (%.1f MB)", arq.name, arq.stat().st_size / 1e6)
            arquivos.append(arq)
    if a.subir:
        tm = import_module("03_tiles_mensal")
        tm.garantir_release(config.TAG_CLIM, f"Climatologia {R0}–{R1} ({config.VERSAO})",
                            f"Normais {R0}–{R1} (semanal, decendial, mensal, anual) e limiares diários "
                            f"P90 de Tmax e P10 de Tmin, calculados do BR-DWGD por scripts/05_climatologia.py. "
                            f"Cite Xavier et al. (2022).", config.REPO)
        tm.subir(config.TAG_CLIM, arquivos, config.REPO)
        log.info("publicado em %s; rode scripts/04_manifest.py para atualizar o manifest", config.TAG_CLIM)


if __name__ == "__main__":
    main()
