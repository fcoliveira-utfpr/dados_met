"""Fase A — baixa o BR-DWGD do GEE e sobe para GitHub Releases, 1 NetCDF por variável × ano.

Fluxo por ano: GEE (12 requests mensais em paralelo) → memória → NetCDF temporário
→ `gh release upload` → confere tamanho/sha256 → apaga. Pico de disco: 1 arquivo (~20–70 MB).
Retomável: anos já presentes na release são pulados.

Uso:
    python scripts/01_exportar_anual.py --variaveis pr --decadas 1961
    python scripts/01_exportar_anual.py --variaveis pr Tmax Tmin --decadas 1961 1971
    python scripts/01_exportar_anual.py                       # tudo (7 variáveis × 1961–2025)
    python scripts/01_exportar_anual.py --variaveis pr --anos 1961 --sem-upload --saida ./teste

Requer: earthengine-api, numpy, xarray, h5netcdf; `gh` autenticado com permissão no repositório.
"""
from __future__ import annotations

import argparse
import calendar
import hashlib
import json
import logging
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import ee
import numpy as np
import xarray as xr

# ----------------------------------------------------------------------------- configuração
PROJETO_GEE = "mapbiomas-brazil"
ASSET = "projects/ee-alexandrexavier/assets/BR-DWGD"
REPO = "fcoliveira-utfpr/dados_met"
VERSAO = "v1"
ANO_INI, ANO_FIM = 1961, 2025

# Grade nativa do asset (inspecionada na etapa 0)
LARGURA, ALTURA = 391, 393
TRANSFORM = dict(scaleX=0.09999847412109375, shearX=0, translateX=-73.9000015258789,
                 shearY=0, scaleY=-0.09999847412109375, translateY=5.400000095367432)
GRID = {"dimensions": {"width": LARGURA, "height": ALTURA},
        "affineTransform": TRANSFORM, "crsCode": "EPSG:4326"}
N_VALIDOS = 71007  # pixels com dado (máscara fixa no tempo)

# valor = bruto × scale + offset ; fill = valor bruto sem dado
VARIAVEIS = {
    "pr":   dict(dtype="int16", scale=0.00686666, offset=225.0,      fill=-32768, units="mm",
                 long_name="precipitação diária", standard_name="precipitation_amount"),
    "Tmax": dict(dtype="int16", scale=0.00106815, offset=15.0,       fill=-32768, units="degC",
                 long_name="temperatura máxima do ar", standard_name="air_temperature"),
    "Tmin": dict(dtype="int16", scale=0.00106815, offset=15.0,       fill=-32768, units="degC",
                 long_name="temperatura mínima do ar", standard_name="air_temperature"),
    "Rs":   dict(dtype="uint8", scale=0.15708661, offset=-0.057087,  fill=0, units="MJ m-2",
                 long_name="radiação solar global diária",
                 standard_name="surface_downwelling_shortwave_flux_in_air"),
    "RH":   dict(dtype="uint8", scale=0.39370079, offset=-0.393701,  fill=0, units="%",
                 long_name="umidade relativa do ar", standard_name="relative_humidity"),
    "u2":   dict(dtype="uint8", scale=0.05905512, offset=-0.059055,  fill=0, units="m s-1",
                 long_name="velocidade do vento a 2 m", standard_name="wind_speed"),
    "ET":   dict(dtype="uint8", scale=0.05118110, offset=-0.0511811, fill=0, units="mm",
                 long_name="evapotranspiração de referência (FAO-56)",
                 standard_name="water_potential_evaporation_amount"),
}

REFERENCIA = ("Xavier, A. C., Scanlon, B. R., King, C. W., & Alves, A. I. (2022). New improved "
              "Brazilian daily weather gridded data (1961–2020). International Journal of "
              "Climatology, 42(16), 8390–8404. https://doi.org/10.1002/joc.7731")

log = logging.getLogger("exportar")


# ----------------------------------------------------------------------------- utilidades
def com_retry(fn, *args, tentativas=6, espera=5, **kw):
    for i in range(tentativas):
        try:
            return fn(*args, **kw)
        except Exception as e:  # erros de cota/rede do GEE e do gh
            if i == tentativas - 1:
                raise
            t = espera * 2 ** i
            log.warning("falhou (%s: %s) — nova tentativa em %ss", type(e).__name__, str(e)[:200], t)
            time.sleep(t)


def gh(*args, capturar=True) -> str:
    r = subprocess.run(["gh", *args], capture_output=capturar, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"gh {' '.join(args[:3])}…: {r.stderr.strip()[:500]}")
    return r.stdout


def sha256(caminho: Path) -> str:
    h = hashlib.sha256()
    with open(caminho, "rb") as f:
        for bloco in iter(lambda: f.read(1 << 20), b""):
            h.update(bloco)
    return h.hexdigest()


def coords():
    t = TRANSFORM
    lon = t["translateX"] + (np.arange(LARGURA) + 0.5) * t["scaleX"]
    lat = t["translateY"] + (np.arange(ALTURA) + 0.5) * t["scaleY"]
    return np.round(lat, 5), np.round(lon, 5)


# ----------------------------------------------------------------------------- GitHub Releases
def tag_de(var: str) -> str:
    return f"{var}-anual-{VERSAO}"


def garantir_release(var: str, repo: str) -> None:
    tag = tag_de(var)
    r = subprocess.run(["gh", "release", "view", tag, "--repo", repo], capture_output=True, text=True)
    if r.returncode == 0:
        return
    m = VARIAVEIS[var]
    notas = (
        f"BR-DWGD — {m['long_name']} (`{var}`, {m['units']}), diário, {ANO_INI}–{ANO_FIM}.\n\n"
        f"Um NetCDF4 por ano (`{var}_AAAA.nc`), grade 0,1° (391×393), EPSG:4326.\n"
        f"Valores empacotados em {m['dtype']}: `valor = bruto × {m['scale']} + {m['offset']}` "
        f"(atributos `scale_factor`/`add_offset`; xarray decodifica automaticamente), "
        f"sem dado = {m['fill']}.\n\n"
        f"Fonte: `{ASSET}` (Google Earth Engine).\n\nCite: {REFERENCIA}\n"
    )
    log.info("criando release %s", tag)
    gh("release", "create", tag, "--repo", repo, "--title", f"BR-DWGD {var} — anual ({VERSAO})",
       "--notes", notas)


def assets_existentes(var: str, repo: str) -> dict[str, dict]:
    rid = gh("api", f"repos/{repo}/releases/tags/{tag_de(var)}", "--jq", ".id").strip()
    out = gh("api", "--paginate", f"repos/{repo}/releases/{rid}/assets?per_page=100",
             "--jq", ".[] | {name, size, digest, state}")
    return {a["name"]: a for a in map(json.loads, out.splitlines()) if a.get("state") == "uploaded"}


# ----------------------------------------------------------------------------- GEE
def baixar_mes(col: ee.ImageCollection, var: str, ano: int, mes: int) -> np.ndarray:
    m = VARIAVEIS[var]
    ndias = calendar.monthrange(ano, mes)[1]
    ini = f"{ano}-{mes:02d}-01"
    fim = ee.Date(ini).advance(1, "month")
    sub = col.filterDate(ini, fim).select(var).sort("system:time_start")
    img = sub.map(lambda i: i.unmask(m["fill"])).toBands()
    arr = com_retry(ee.data.computePixels,
                    {"expression": img, "fileFormat": "NUMPY_NDARRAY", "grid": GRID})
    campos = sorted(arr.dtype.names)  # BRDWGDAAAAMMDD_var → ordem cronológica
    if len(campos) != ndias:
        raise RuntimeError(f"{var} {ano}-{mes:02d}: {len(campos)} imagens, esperado {ndias}")
    return np.stack([arr[c] for c in campos]).astype(m["dtype"], copy=False)


def baixar_ano(col: ee.ImageCollection, var: str, ano: int, workers: int) -> np.ndarray:
    with ThreadPoolExecutor(workers) as ex:
        meses = list(ex.map(lambda mm: baixar_mes(col, var, ano, mm), range(1, 13)))
    dados = np.concatenate(meses)
    ndias = 366 if calendar.isleap(ano) else 365
    assert dados.shape == (ndias, ALTURA, LARGURA), dados.shape
    validos = (dados != VARIAVEIS[var]["fill"]).sum(axis=(1, 2))
    if validos.max() > N_VALIDOS or validos.min() < N_VALIDOS * 0.99:
        log.warning("%s %d: nº de pixels válidos fora do esperado (min %d, max %d, esperado %d)",
                    var, ano, validos.min(), validos.max(), N_VALIDOS)
    return dados


# ----------------------------------------------------------------------------- NetCDF
def escrever_netcdf(dados: np.ndarray, var: str, ano: int, caminho: Path) -> None:
    m = VARIAVEIS[var]
    lat, lon = coords()
    tempo = np.arange(f"{ano}-01-01", f"{ano + 1}-01-01", dtype="datetime64[D]").astype("datetime64[ns]")
    da = xr.DataArray(
        dados, dims=("time", "lat", "lon"), coords={"time": tempo, "lat": lat, "lon": lon}, name=var,
        attrs={"scale_factor": m["scale"], "add_offset": m["offset"], "units": m["units"],
               "long_name": m["long_name"], "standard_name": m["standard_name"]},
    )
    ds = da.to_dataset()
    ds["lat"].attrs = {"units": "degrees_north", "standard_name": "latitude"}
    ds["lon"].attrs = {"units": "degrees_east", "standard_name": "longitude"}
    ds.attrs = {
        "title": f"BR-DWGD {var} {ano}", "Conventions": "CF-1.8",
        "source": f"Google Earth Engine: {ASSET}", "references": REFERENCIA,
        "history": f"exportado por scripts/01_exportar_anual.py ({REPO})",
        "grid": "0.1 deg (0.09999847), EPSG:4326, pixel centers",
    }
    enc = {var: {"_FillValue": np.array(m["fill"], dtype=m["dtype"]), "dtype": m["dtype"],
                 "zlib": True, "complevel": 5, "shuffle": True,
                 "chunksizes": (31, ALTURA, LARGURA)},
           "time": {"units": f"days since {ANO_INI}-01-01", "calendar": "standard", "dtype": "int32"}}
    ds.to_netcdf(caminho, engine="h5netcdf", encoding=enc)


# ----------------------------------------------------------------------------- principal
def processar_ano(col, var, ano, args, existentes, tmpdir: Path) -> None:
    nome = f"{var}_{ano}.nc"
    if nome in existentes and not args.sobrescrever:
        log.info("%s já está na release — pulando", nome)
        return
    t0 = time.time()
    dados = baixar_ano(col, var, ano, args.workers)
    t1 = time.time()
    destino = (Path(args.saida) if args.sem_upload else tmpdir) / nome
    destino.parent.mkdir(parents=True, exist_ok=True)
    escrever_netcdf(dados, var, ano, destino)
    tam, dig = destino.stat().st_size, sha256(destino)
    if args.sem_upload:
        log.info("%s salvo em %s (%.1f MB, GEE %.0fs)", nome, destino, tam / 1e6, t1 - t0)
        return
    com_retry(gh, "release", "upload", tag_de(var), str(destino), "--repo", args.repo, "--clobber",
              tentativas=4)
    remoto = assets_existentes(var, args.repo).get(nome)
    destino.unlink()
    if not remoto or remoto["size"] != tam:
        raise RuntimeError(f"{nome}: upload não confere (local {tam} B, remoto {remoto})")
    if remoto.get("digest") and remoto["digest"] != f"sha256:{dig}":
        raise RuntimeError(f"{nome}: sha256 diferente ({remoto['digest']} ≠ {dig})")
    log.info("%s ✔ %.1f MB  (GEE %.0fs, total %.0fs)", nome, tam / 1e6, t1 - t0, time.time() - t0)


def anos_alvo(args) -> list[int]:
    if args.anos:
        return sorted(set(args.anos))
    decadas = args.decadas or list(range(ANO_INI, ANO_FIM + 1, 10))
    anos = [a for d in decadas for a in range(d, d + 10) if ANO_INI <= a <= ANO_FIM]
    return sorted(set(anos))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variaveis", nargs="+", choices=list(VARIAVEIS), default=list(VARIAVEIS))
    ap.add_argument("--decadas", nargs="+", type=int,
                    help="ano inicial de cada década: 1961 1971 … 2021 (1961 = 1961–1970)")
    ap.add_argument("--anos", nargs="+", type=int, help="anos específicos (sobrepõe --decadas)")
    ap.add_argument("--workers", type=int, default=4, help="requests mensais simultâneos ao GEE")
    ap.add_argument("--projeto", default=PROJETO_GEE)
    ap.add_argument("--repo", default=REPO)
    ap.add_argument("--sobrescrever", action="store_true", help="reenvia anos já presentes")
    ap.add_argument("--sem-upload", action="store_true", help="só grava localmente em --saida (teste)")
    ap.add_argument("--saida", default="saida_teste")
    args = ap.parse_args()

    Path("logs").mkdir(exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        handlers=[logging.StreamHandler(sys.stdout),
                                  logging.FileHandler("logs/exportar_anual.log", encoding="utf-8")])
    ee.Initialize(project=args.projeto, opt_url="https://earthengine-highvolume.googleapis.com")
    col = ee.ImageCollection(ASSET)
    anos = anos_alvo(args)
    log.info("variáveis %s | anos %d–%d (%d)", args.variaveis, anos[0], anos[-1], len(anos))

    falhas = []
    tmpdir = Path(tempfile.mkdtemp(prefix="brdwgd_"))
    try:
        for var in args.variaveis:
            existentes = {}
            if not args.sem_upload:
                garantir_release(var, args.repo)
                existentes = assets_existentes(var, args.repo)
            for ano in anos:
                try:
                    processar_ano(col, var, ano, args, existentes, tmpdir)
                except Exception as e:
                    log.error("%s %d FALHOU: %s", var, ano, e)
                    falhas.append(f"{var}_{ano}")
                    for p in tmpdir.glob("*.nc"):
                        p.unlink()
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    if falhas:
        log.error("falharam %d: %s — rode de novo o mesmo comando para retomar", len(falhas), falhas)
        sys.exit(1)
    log.info("concluído sem falhas")


if __name__ == "__main__":
    main()
