"""Constantes do conjunto de dados publicado nas releases de fcoliveira-utfpr/dados_met."""
import os
from pathlib import Path

REPO = "fcoliveira-utfpr/dados_met"
VERSAO = "v1"
URL_BASE = f"https://github.com/{REPO}/releases/download"

ANO_INI, ANO_FIM = 1961, 2025

# grade nativa do BR-DWGD (EPSG:4326)
LARGURA, ALTURA = 391, 393
DX = 0.09999847412109375
X0, Y0 = -73.9000015258789, 5.400000095367432  # canto superior esquerdo
TILE = 20

VARIAVEIS = {
    "pr":   dict(nome="precipitação", units="mm", agg_mensal="soma"),
    "Tmax": dict(nome="temperatura máxima", units="°C", agg_mensal="media"),
    "Tmin": dict(nome="temperatura mínima", units="°C", agg_mensal="media"),
    "Rs":   dict(nome="radiação solar", units="MJ m-2", agg_mensal="media"),
    "RH":   dict(nome="umidade relativa", units="%", agg_mensal="media"),
    "u2":   dict(nome="vento a 2 m", units="m s-1", agg_mensal="media"),
    "ET":   dict(nome="evapotranspiração de referência", units="mm", agg_mensal="soma"),
    # derivada: (Tmax + Tmin) / 2, calculada na leitura (o BR-DWGD não traz a média diária)
    "Tmed": dict(nome="temperatura média", units="°C", agg_mensal="media", derivada=("Tmax", "Tmin")),
}

CITACAO = ("Xavier, A. C., Scanlon, B. R., King, C. W., & Alves, A. I. (2022). New improved Brazilian "
           "daily weather gridded data (1961–2020). International Journal of Climatology, 42(16), "
           "8390–8404. https://doi.org/10.1002/joc.7731")


def pasta_cache() -> Path:
    p = Path(os.environ.get("BRDWGD_CACHE", Path.home() / ".cache" / "brdwgd"))
    p.mkdir(parents=True, exist_ok=True)
    return p


def tag_anual(var):
    return f"{var}-anual-{VERSAO}"


def tag_tiles(var):
    return f"{var}-tiles-{VERSAO}"


TAG_MENSAL = f"mensal-{VERSAO}"
TAG_AUX = f"aux-{VERSAO}"
TAG_CLIM = f"clim-{VERSAO}"          # normais 1991–2020 e limiares de ondas de calor/frio
REFERENCIA = (1991, 2020)            # normal climatológica padrão da OMM
