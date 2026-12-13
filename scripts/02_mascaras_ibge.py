"""Fase D — máscaras de município e estado (IBGE 2024) na grade do BR-DWGD → release aux-v1.

Baixa a Malha Municipal 2024 e a malha de UFs do IBGE para uma pasta temporária, calcula
para cada município/UF as células da grade 0,1° que o tocam e a fração de cada célula
dentro dele, grava arquivos pequenos (parquet + NetCDF da grade), sobe e apaga tudo.

Saídas (release aux-v1):
    grade.nc                   lat, lon e máscara de pixels com dado
    municipios.parquet         cod_ibge, nome, uf, cod_uf, area_km2, bbox, centroide, n_celulas
    municipios_celulas.parquet cod_ibge, i (linha/lat), j (coluna/lon), frac_celula, valido, vizinho
    municipios_geom.parquet    cod_ibge, geometria simplificada (WKB, tolerância 0,005°)
    estados.parquet / estados_celulas.parquet / estados_geom.parquet  (idem, chave cod_uf)

`frac_celula` = área da interseção ÷ área da célula (0–1). Município sem nenhuma célula
válida recebe a célula válida mais próxima do centroide, marcada com `vizinho=True`.

Uso:
    python scripts/02_mascaras_ibge.py               # gera e sobe
    python scripts/02_mascaras_ibge.py --sem-upload --saida ./aux_teste
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import zipfile
from pathlib import Path

import ee
import numpy as np
import pandas as pd
import shapefile  # pyshp
import shapely
import xarray as xr

sys.path.insert(0, str(Path(__file__).parent))
from importlib import import_module

exp = import_module("01_exportar_anual")  # reaproveita grade, asset e repositório

IBGE = ("https://geoftp.ibge.gov.br/organizacao_do_territorio/malhas_territoriais/"
        "malhas_municipais/municipio_2024/Brasil/")
ARQUIVOS = {"municipios": "BR_Municipios_2024.zip", "estados": "BR_UF_2024.zip"}
TAG = f"aux-{exp.VERSAO}"
TOL_SIMPLIFICA = 0.005


def baixar(url: str, destino: Path) -> Path:
    print(f"baixando {url}")
    urllib.request.urlretrieve(url, destino)
    return destino


def ler_shapefile(zip_path: Path, pasta: Path) -> tuple[pd.DataFrame, np.ndarray]:
    with zipfile.ZipFile(zip_path) as z:
        z.extractall(pasta)
    shp = next(pasta.rglob("*.shp"))
    cpg = shp.with_suffix(".cpg")
    enc = cpg.read_text().strip() if cpg.exists() else "utf-8"
    enc = "utf-8" if enc.upper().replace("-", "") == "UTF8" else enc
    r = shapefile.Reader(str(shp), encoding=enc)
    campos = [f[0] for f in r.fields[1:]]
    atributos = pd.DataFrame([list(rec) for rec in r.records()], columns=campos)
    geoms = np.array([shapely.geometry.shape(s.__geo_interface__) for s in r.shapes()], dtype=object)
    geoms = shapely.make_valid(geoms)
    return atributos, geoms


def mascara_validos(projeto: str) -> np.ndarray:
    ee.Initialize(project=projeto)
    img = ee.ImageCollection(exp.ASSET).first().select("pr").mask().toByte()
    arr = ee.data.computePixels({"expression": img, "fileFormat": "NUMPY_NDARRAY", "grid": exp.GRID})
    m = arr[arr.dtype.names[0]] if arr.dtype.names else arr
    return m.astype(bool)


def celulas() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    t = exp.TRANSFORM
    dx, dy = t["scaleX"], t["scaleY"]
    jj, ii = np.meshgrid(np.arange(exp.LARGURA), np.arange(exp.ALTURA))
    x0 = t["translateX"] + jj * dx
    y0 = t["translateY"] + ii * dy
    caixas = shapely.box(x0, y0 + dy, x0 + dx, y0).ravel()
    return caixas, ii.ravel(), jj.ravel()


def cruzar(geoms, chaves, caixas, ii, jj, validos) -> pd.DataFrame:
    arvore = shapely.STRtree(caixas)
    area_cel = shapely.area(caixas[0])
    lat, lon = exp.coords()
    idx_validos = np.flatnonzero(validos.ravel())
    pts_validos = np.column_stack([lon[jj[idx_validos]], lat[ii[idx_validos]]])
    partes = []
    for chave, g in zip(chaves, geoms):
        cand = arvore.query(g, predicate="intersects")
        frac = shapely.area(shapely.intersection(caixas[cand], g)) / area_cel if len(cand) else np.array([])
        ok = frac > 1e-6
        cand, frac = cand[ok], frac[ok]
        val = validos.ravel()[cand]
        df = pd.DataFrame({"chave": chave, "i": ii[cand], "j": jj[cand],
                           "frac_celula": frac, "valido": val, "vizinho": False})
        if not val.any():  # município pequeno/costeiro sem célula com dado → vizinho mais próximo
            c = shapely.centroid(g)
            d = np.hypot(pts_validos[:, 0] - c.x, pts_validos[:, 1] - c.y)
            k = idx_validos[d.argmin()]
            if d.min() <= 0.5:
                df = pd.concat([df, pd.DataFrame({"chave": [chave], "i": [ii[k]], "j": [jj[k]],
                                                  "frac_celula": [0.0], "valido": [True],
                                                  "vizinho": [True]})])
        partes.append(df)
    out = pd.concat(partes, ignore_index=True)
    return out.astype({"i": "int16", "j": "int16", "frac_celula": "float32"})


def info(atrib: pd.DataFrame, geoms, cel: pd.DataFrame, chave: str) -> pd.DataFrame:
    b = shapely.bounds(geoms)
    c = shapely.centroid(geoms)
    df = atrib.copy()
    df["lon_min"], df["lat_min"], df["lon_max"], df["lat_max"] = b.T
    df["lon_centroide"], df["lat_centroide"] = shapely.get_x(c), shapely.get_y(c)
    n = cel[cel.valido].groupby("chave").size()
    df["n_celulas"] = df[chave].map(n).fillna(0).astype("int32")
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--projeto", default=exp.PROJETO_GEE)
    ap.add_argument("--repo", default=exp.REPO)
    ap.add_argument("--sem-upload", action="store_true")
    ap.add_argument("--saida", default="aux_teste")
    args = ap.parse_args()

    tmp = Path(tempfile.mkdtemp(prefix="brdwgd_aux_"))
    out = Path(args.saida) if args.sem_upload else tmp / "saida"
    out.mkdir(parents=True, exist_ok=True)
    try:
        validos = mascara_validos(args.projeto)
        print(f"pixels válidos: {validos.sum()}")
        lat, lon = exp.coords()
        xr.Dataset({"mascara": (("lat", "lon"), validos.astype("uint8"),
                                {"long_name": "1 = pixel com dado no BR-DWGD"})},
                   coords={"lat": lat, "lon": lon},
                   attrs={"source": exp.ASSET, "transform": json.dumps(exp.TRANSFORM)}
                   ).to_netcdf(out / "grade.nc", engine="h5netcdf")

        caixas, ii, jj = celulas()
        resumo = {}
        for nivel, arq in ARQUIVOS.items():
            pasta = tmp / nivel
            pasta.mkdir()
            atrib, geoms = ler_shapefile(baixar(IBGE + arq, tmp / arq), pasta)
            (tmp / arq).unlink()
            if nivel == "municipios":
                atrib = atrib.rename(columns={"CD_MUN": "cod_ibge", "NM_MUN": "nome", "CD_UF": "cod_uf",
                                              "SIGLA_UF": "uf", "AREA_KM2": "area_km2"})
                chave = "cod_ibge"
            else:
                atrib = atrib.rename(columns={"CD_UF": "cod_uf", "NM_UF": "nome", "SIGLA_UF": "uf",
                                              "AREA_KM2": "area_km2"})
                chave = "cod_uf"
            atrib[chave] = atrib[chave].astype("int32")
            if "cod_uf" in atrib and chave != "cod_uf":
                atrib["cod_uf"] = atrib["cod_uf"].astype("int8")
            print(f"{nivel}: {len(atrib)} feições; cruzando com a grade…")
            cel = cruzar(geoms, atrib[chave].to_numpy(), caixas, ii, jj, validos)
            tab = info(atrib, geoms, cel, chave)
            cel = cel.rename(columns={"chave": chave})
            tab.to_parquet(out / f"{nivel}.parquet", index=False)
            cel.to_parquet(out / f"{nivel}_celulas.parquet", index=False)
            simpl = shapely.simplify(geoms, TOL_SIMPLIFICA, preserve_topology=True)
            pd.DataFrame({chave: atrib[chave], "wkb": shapely.to_wkb(simpl)}).to_parquet(
                out / f"{nivel}_geom.parquet", index=False)
            sem = tab.loc[tab.n_celulas == 0, [chave, "nome"]]
            viz = cel.loc[cel.vizinho, chave].nunique()
            resumo[nivel] = dict(n=len(tab), sem_celula=sem.to_dict("records"), com_vizinho=viz)
            print(f"  {len(cel)} pares célula×{nivel[:-1]}; {viz} usam célula vizinha; "
                  f"sem célula: {sem.to_dict('records')}")
            shutil.rmtree(pasta)

        (out / "aux_resumo.json").write_text(json.dumps(resumo, ensure_ascii=False, indent=2, default=str))
        for p in sorted(out.iterdir()):
            print(f"  {p.name}: {p.stat().st_size / 1e6:.2f} MB")

        if not args.sem_upload:
            r = subprocess.run(["gh", "release", "view", TAG, "--repo", args.repo], capture_output=True)
            if r.returncode != 0:
                subprocess.run(["gh", "release", "create", TAG, "--repo", args.repo,
                                "--title", f"BR-DWGD auxiliares ({exp.VERSAO})", "--notes",
                                "Grade do BR-DWGD e máscaras de município/UF derivadas da Malha "
                                "Municipal 2024 do IBGE (fração de cada célula 0,1° dentro de cada "
                                "município/UF). Fonte das malhas: IBGE."], check=True)
            subprocess.run(["gh", "release", "upload", TAG, *map(str, sorted(out.iterdir())),
                            "--repo", args.repo, "--clobber"], check=True)
            print(f"enviado para a release {TAG}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
