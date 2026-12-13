"""Etapa 0 — inspeciona a estrutura do asset BR-DWGD no Google Earth Engine.

Uso:
    pip install earthengine-api
    earthengine authenticate
    python scripts/00_inspecionar_asset.py --projeto mapbiomas-brazil

Grava o resultado em inspecao_asset.json (só metadados, alguns KB).
"""
import argparse
import json

import ee

ASSET = "projects/ee-alexandrexavier/assets/BR-DWGD"
PONTO_TESTE = (-53.06, -25.70)  # lon, lat (Francisco Beltrão/PR) — só para ver valores brutos


def resumo_imagem(img: ee.Image) -> dict:
    """Bandas, tipos, projeção e uma amostra de valores brutos de uma imagem."""
    info = img.getInfo()
    bandas = [
        {
            "id": b["id"],
            "tipo": b.get("data_type"),
            "crs": b.get("crs"),
            "transform": b.get("crs_transform"),
            "dimensoes": b.get("dimensions"),
        }
        for b in info["bands"]
    ]
    amostra = (
        img.sample(ee.Geometry.Point(PONTO_TESTE), scale=1000, numPixels=1)
        .first()
        .getInfo()
    )
    return {
        "id": info.get("id"),
        "propriedades": info.get("properties", {}),
        "bandas": bandas,
        "amostra_bruta_no_ponto": amostra["properties"] if amostra else None,
    }


def resumo_colecao(col_id: str) -> dict:
    col = ee.ImageCollection(col_id)
    datas = col.aggregate_array("system:time_start")
    n = col.size().getInfo()
    t0 = ee.Date(datas.reduce(ee.Reducer.min())).format("YYYY-MM-dd").getInfo()
    t1 = ee.Date(datas.reduce(ee.Reducer.max())).format("YYYY-MM-dd").getInfo()
    return {
        "tipo": "IMAGE_COLLECTION",
        "id": col_id,
        "n_imagens": n,
        "primeira_data": t0,
        "ultima_data": t1,
        "primeira_imagem": resumo_imagem(col.sort("system:time_start").first()),
    }


def inspecionar(asset_id: str) -> dict:
    meta = ee.data.getAsset(asset_id)
    tipo = meta["type"]
    print(f"{asset_id}: {tipo}")
    if tipo == "IMAGE_COLLECTION":
        return resumo_colecao(asset_id)
    if tipo == "IMAGE":
        return {"tipo": "IMAGE", **resumo_imagem(ee.Image(asset_id))}
    if tipo == "FOLDER":
        filhos = ee.data.listAssets({"parent": asset_id})["assets"]
        return {
            "tipo": "FOLDER",
            "id": asset_id,
            "filhos": [inspecionar(f["name"].replace("projects/earthengine-legacy/assets/", ""))
                       for f in filhos],
        }
    return {"tipo": tipo, "id": asset_id, "meta": meta}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--projeto", default="mapbiomas-brazil", help="ID do projeto Google Cloud registrado no GEE")
    ap.add_argument("--asset", default=ASSET)
    ap.add_argument("--saida", default="inspecao_asset.json")
    args = ap.parse_args()

    ee.Initialize(project=args.projeto)
    resultado = inspecionar(args.asset)
    with open(args.saida, "w", encoding="utf-8") as f:
        json.dump(resultado, f, indent=2, ensure_ascii=False)
    print(json.dumps(resultado, indent=2, ensure_ascii=False)[:4000])
    print(f"\nSalvo em {args.saida}")


if __name__ == "__main__":
    main()
