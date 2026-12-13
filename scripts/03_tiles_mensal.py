"""Fases B e C — a partir dos anuais já publicados, gera tiles (série completa) e agregados mensais.

Por variável:
  1. baixa cada `{var}_AAAA.nc` da release `{var}-anual-v1` (confere sha256), copia os pixels
     com dado para uma matriz em disco (memmap, tempo × pixels válidos) e acumula o agregado
     mensal em memória; apaga o anual.
  2. Fase B: corta a matriz em tiles de 20×20 células (≈2°×2°) com a série 1961–2025 inteira
     → `{var}_r{RR}_c{CC}.nc` na release `{var}-tiles-v1` (só tiles com algum pixel com dado).
  3. Fase C: grava `{var}_mensal.nc` (soma mensal p/ pr e ET; média p/ demais) na release `mensal-v1`.
  4. apaga a pasta temporária.

Pico de disco: ~3,4 GB (int16) ou ~1,7 GB (uint8) por variável, liberado ao final dela.
Retomável: tiles e mensais já publicados são pulados; variável completa não é nem baixada.

Uso:
    python scripts/03_tiles_mensal.py                  # todas as variáveis
    python scripts/03_tiles_mensal.py --variaveis pr
"""
from __future__ import annotations

import argparse
import logging
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from importlib import import_module
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).parent))
exp = import_module("01_exportar_anual")

TILE = 20  # células por lado (0,1° → ~2°)
ANOS = list(range(exp.ANO_INI, exp.ANO_FIM + 1))
TEMPO = np.arange(f"{exp.ANO_INI}-01-01", f"{exp.ANO_FIM + 1}-01-01", dtype="datetime64[D]")
MESES = np.arange(f"{exp.ANO_INI}-01", f"{exp.ANO_FIM + 1}-01", dtype="datetime64[M]")
TAG_MENSAL = f"mensal-{exp.VERSAO}"

# agregação mensal e empacotamento int16 (valor = bruto × scale), sem dado = -32768
MENSAL = {
    "pr":   dict(agg="soma",  scale=0.1,   units="mm mes-1"),
    "ET":   dict(agg="soma",  scale=0.02,  units="mm mes-1"),
    "Tmax": dict(agg="media", scale=0.01,  units="degC"),
    "Tmin": dict(agg="media", scale=0.01,  units="degC"),
    "Rs":   dict(agg="media", scale=0.01,  units="MJ m-2 dia-1"),
    "RH":   dict(agg="media", scale=0.01,  units="%"),
    "u2":   dict(agg="media", scale=0.001, units="m s-1"),
}

log = logging.getLogger("tiles_mensal")


# ----------------------------------------------------------------------------- índices dos tiles
def ordem_pixels(validos: np.ndarray):
    """Pixels válidos ordenados por (faixa de tiles, tile, linha, coluna) → leitura contígua por faixa."""
    ii, jj = np.nonzero(validos)
    tr, tc = ii // TILE, jj // TILE
    o = np.lexsort((jj, ii, tc, tr))
    return ii[o], jj[o], tr[o], tc[o]


def nome_tile(var, r, c):
    return f"{var}_r{r:02d}_c{c:02d}.nc"


def url_asset(repo, tag, nome):
    return f"https://github.com/{repo}/releases/download/{tag}/{nome}"


def garantir_release(tag, titulo, notas, repo):
    if subprocess.run(["gh", "release", "view", tag, "--repo", repo], capture_output=True).returncode:
        log.info("criando release %s", tag)
        exp.gh("release", "create", tag, "--repo", repo, "--title", titulo, "--notes", notas)


def assets(tag, repo) -> dict:
    rid = exp.gh("api", f"repos/{repo}/releases/tags/{tag}", "--jq", ".id").strip()
    import json
    out = exp.gh("api", "--paginate", f"repos/{repo}/releases/{rid}/assets?per_page=100",
                 "--jq", ".[] | {name, size, digest, state}")
    return {a["name"]: a for a in map(json.loads, out.splitlines()) if a.get("state") == "uploaded"}


def subir(tag, arquivos: list[Path], repo):
    exp.com_retry(exp.gh, "release", "upload", tag, *map(str, arquivos), "--repo", repo, "--clobber",
                  tentativas=4)
    remoto = assets(tag, repo)
    for a in arquivos:
        r = remoto.get(a.name)
        if not r or r["size"] != a.stat().st_size:
            raise RuntimeError(f"{a.name}: upload não confere")
        if r.get("digest") and r["digest"] != f"sha256:{exp.sha256(a)}":
            raise RuntimeError(f"{a.name}: sha256 diferente")
        a.unlink()


# ----------------------------------------------------------------------------- escrita
def escrever_tile(serie: np.ndarray, var, r, c, ii_loc, jj_loc, caminho: Path):
    m = exp.VARIAVEIS[var]
    lat, lon = exp.coords()
    i0, j0 = r * TILE, c * TILE
    i1, j1 = min(i0 + TILE, exp.ALTURA), min(j0 + TILE, exp.LARGURA)
    cubo = np.full((len(TEMPO), i1 - i0, j1 - j0), m["fill"], dtype=m["dtype"])
    cubo[:, ii_loc - i0, jj_loc - j0] = serie
    ds = xr.DataArray(
        cubo, dims=("time", "lat", "lon"), name=var,
        coords={"time": TEMPO.astype("datetime64[ns]"), "lat": lat[i0:i1], "lon": lon[j0:j1]},
        attrs={"scale_factor": m["scale"], "add_offset": m["offset"], "units": m["units"],
               "long_name": m["long_name"], "standard_name": m["standard_name"]},
    ).to_dataset()
    ds.attrs = {"title": f"BR-DWGD {var} tile r{r:02d} c{c:02d} {exp.ANO_INI}-{exp.ANO_FIM}",
                "Conventions": "CF-1.8", "source": f"Google Earth Engine: {exp.ASSET}",
                "references": exp.REFERENCIA, "tile": f"linhas {i0}-{i1 - 1}, colunas {j0}-{j1 - 1} da grade 391x393",
                "history": f"scripts/03_tiles_mensal.py ({exp.REPO})"}
    enc = {var: {"_FillValue": np.array(m["fill"], dtype=m["dtype"]), "dtype": m["dtype"], "zlib": True,
                 "complevel": 5, "shuffle": True, "chunksizes": (len(TEMPO), i1 - i0, j1 - j0)},
           "time": {"units": f"days since {exp.ANO_INI}-01-01", "calendar": "standard", "dtype": "int32"}}
    ds.to_netcdf(caminho, engine="h5netcdf", encoding=enc)


def escrever_mensal(mensal: np.ndarray, var, caminho: Path):
    cfg = MENSAL[var]
    m = exp.VARIAVEIS[var]
    lat, lon = exp.coords()
    bruto = np.where(np.isfinite(mensal), np.round(mensal / cfg["scale"]), -32768).astype("int16")
    nome = "soma" if cfg["agg"] == "soma" else "média"
    ds = xr.DataArray(
        bruto, dims=("time", "lat", "lon"), name=var,
        coords={"time": MESES.astype("datetime64[D]").astype("datetime64[ns]"), "lat": lat, "lon": lon},
        attrs={"scale_factor": cfg["scale"], "add_offset": 0.0, "units": cfg["units"],
               "long_name": f"{m['long_name']} — {nome} mensal", "cell_methods": f"time: {'sum' if cfg['agg'] == 'soma' else 'mean'}"},
    ).to_dataset()
    ds.attrs = {"title": f"BR-DWGD {var} mensal {exp.ANO_INI}-{exp.ANO_FIM}", "Conventions": "CF-1.8",
                "source": f"Google Earth Engine: {exp.ASSET}", "references": exp.REFERENCIA,
                "history": f"scripts/03_tiles_mensal.py ({exp.REPO}), a partir de {var}-anual-{exp.VERSAO}"}
    enc = {var: {"_FillValue": np.int16(-32768), "dtype": "int16", "zlib": True, "complevel": 5,
                 "shuffle": True, "chunksizes": (12, exp.ALTURA, exp.LARGURA)},
           "time": {"units": f"days since {exp.ANO_INI}-01-01", "calendar": "standard", "dtype": "int32"}}
    ds.to_netcdf(caminho, engine="h5netcdf", encoding=enc)


# ----------------------------------------------------------------------------- por variável
def processar(var, validos, args):
    tag_anual, tag_tiles = f"{var}-anual-{exp.VERSAO}", f"{var}-tiles-{exp.VERSAO}"
    m = exp.VARIAVEIS[var]
    ii, jj, tr, tc = ordem_pixels(validos)
    tiles = sorted(set(zip(tr.tolist(), tc.tolist())))
    garantir_release(tag_tiles, f"BR-DWGD {var} — tiles {exp.ANO_INI}–{exp.ANO_FIM} ({exp.VERSAO})",
                     f"BR-DWGD `{var}` ({m['units']}): série diária {exp.ANO_INI}–{exp.ANO_FIM} em tiles de "
                     f"{TILE}×{TILE} células (~2°×2°) da grade 391×393. Tile `r{{RR}}_c{{CC}}` cobre as linhas "
                     f"RR·{TILE}… e colunas CC·{TILE}… da grade (ver `grade.nc` em aux-{exp.VERSAO}). "
                     f"Mesmo empacotamento dos anuais.\n\nCite: {exp.REFERENCIA}\n", args.repo)
    garantir_release(TAG_MENSAL, f"BR-DWGD — agregados mensais ({exp.VERSAO})",
                     "Agregados mensais 1961–2025 na grade 391×393: soma mensal para pr e ET; média "
                     "mensal para Tmax, Tmin, Rs, RH e u2. int16 com scale_factor.\n\n"
                     f"Cite: {exp.REFERENCIA}\n", args.repo)
    ja_tiles = assets(tag_tiles, args.repo)
    ja_mensal = assets(TAG_MENSAL, args.repo)
    faltam = [t for t in tiles if nome_tile(var, *t) not in ja_tiles]
    falta_mensal = f"{var}_mensal.nc" not in ja_mensal
    if not faltam and not falta_mensal:
        log.info("%s: %d tiles e mensal já publicados — pulando", var, len(tiles))
        return
    log.info("%s: faltam %d/%d tiles%s", var, len(faltam), len(tiles), " e o mensal" if falta_mensal else "")

    tmp = Path(tempfile.mkdtemp(prefix=f"brdwgd_{var}_", dir=args.tmp))
    try:
        mm = np.lib.format.open_memmap(tmp / "serie.npy", mode="w+", dtype=m["dtype"],
                                       shape=(len(TEMPO), len(ii)))
        mensal = np.full((len(MESES), exp.ALTURA, exp.LARGURA), np.nan, dtype="float32")
        anuais = assets(tag_anual, args.repo)
        t0, k_mes = 0, 0
        for ano in ANOS:
            nome = f"{var}_{ano}.nc"
            arq = tmp / nome
            exp.com_retry(urllib.request.urlretrieve, url_asset(args.repo, tag_anual, nome), arq)
            dig = anuais[nome].get("digest")
            if dig and dig != f"sha256:{exp.sha256(arq)}":
                raise RuntimeError(f"{nome}: sha256 do download não confere")
            with xr.open_dataset(arq, engine="h5netcdf", mask_and_scale=False) as ds:
                bruto = ds[var].values
                datas = ds.time.values.astype("datetime64[D]")
            assert datas[0] == TEMPO[t0] and len(datas) == bruto.shape[0], (nome, datas[0], TEMPO[t0])
            mm[t0:t0 + len(datas)] = bruto[:, ii, jj]
            valor = np.where(bruto == m["fill"], np.nan, bruto * m["scale"] + m["offset"]).astype("float32")
            meses_ano = datas.astype("datetime64[M]")
            for mes in np.unique(meses_ano):
                bloco = valor[meses_ano == mes]
                mensal[k_mes] = bloco.sum(0) if MENSAL[var]["agg"] == "soma" else bloco.mean(0)
                k_mes += 1
            mensal[k_mes - 12:k_mes, ~validos] = np.nan
            t0 += len(datas)
            arq.unlink()
            if ano % 10 == 0:
                log.info("%s: lido até %d", var, ano)
        assert t0 == len(TEMPO) and k_mes == len(MESES)
        mm.flush()

        # Fase C
        if falta_mensal:
            arq = tmp / f"{var}_mensal.nc"
            escrever_mensal(mensal, var, arq)
            log.info("%s: mensal %.1f MB → %s", var, arq.stat().st_size / 1e6, TAG_MENSAL)
            subir(TAG_MENSAL, [arq], args.repo)
        del mensal

        # Fase B — uma faixa de tiles por vez (leitura contígua da memmap)
        for r in sorted({t[0] for t in faltam}):
            cols = np.flatnonzero(tr == r)
            a, b = cols[0], cols[-1] + 1
            faixa = np.asarray(mm[:, a:b])
            lote = []
            for c in sorted({t[1] for t in faltam if t[0] == r}):
                sel = np.flatnonzero(tc[a:b] == c)
                arq = tmp / nome_tile(var, r, c)
                escrever_tile(faixa[:, sel], var, r, c, ii[a:b][sel], jj[a:b][sel], arq)
                lote.append(arq)
            mb = sum(a.stat().st_size for a in lote) / 1e6
            subir(tag_tiles, lote, args.repo)
            log.info("%s: faixa r%02d ✔ %d tiles (%.0f MB)", var, r, len(lote), mb)
        log.info("%s ✔ concluída", var)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variaveis", nargs="+", choices=list(exp.VARIAVEIS), default=list(exp.VARIAVEIS))
    ap.add_argument("--repo", default=exp.REPO)
    ap.add_argument("--tmp", default=None, help="pasta para temporários (padrão: do sistema)")
    args = ap.parse_args()

    Path("logs").mkdir(exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        handlers=[logging.StreamHandler(sys.stdout),
                                  logging.FileHandler("logs/tiles_mensal.log", encoding="utf-8")])
    arq = Path(tempfile.mkdtemp(prefix="brdwgd_grade_")) / "grade.nc"
    urllib.request.urlretrieve(url_asset(args.repo, f"aux-{exp.VERSAO}", "grade.nc"), arq)
    with xr.open_dataset(arq, engine="h5netcdf") as g:
        validos = g.mascara.values.astype(bool)
    shutil.rmtree(arq.parent)
    log.info("pixels válidos: %d", validos.sum())

    falhas = []
    for var in args.variaveis:
        t = time.time()
        try:
            processar(var, validos, args)
            log.info("%s: %.0f min", var, (time.time() - t) / 60)
        except Exception as e:
            log.exception("%s FALHOU: %s", var, e)
            falhas.append(var)
    if falhas:
        log.error("falharam: %s — rode de novo para retomar", falhas)
        sys.exit(1)
    log.info("concluído sem falhas")


if __name__ == "__main__":
    main()
