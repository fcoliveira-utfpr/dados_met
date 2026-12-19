"""brdwgd — dados meteorológicos diários do BR-DWGD (Xavier et al.) para ponto, município, estado e Brasil.

    import brdwgd as bd
    df = bd.ponto(-25.70, -53.06, "1991-01-01", "2020-12-31", ["pr", "Tmax"])
    m  = bd.mapa("pr", "2024-01-01", "2024-01-31", area="estado", codigo="PR")
    bd.plotar(m)
    dec = bd.ponto(-25.70, -53.06, "2024-01-01", "2024-12-31", escala="decendial")   # 36 decêndios
    bd.anomalia("pr", "2024-01-01", "2024-12-31", area="estado", codigo="PR", tipo="relativa")
    bd.ondas_calor("2024-01-01", "2024-12-31", -25.70, -53.06, escala="mensal")

Os dados vêm das releases de github.com/fcoliveira-utfpr/dados_met e ficam em cache em
~/.cache/brdwgd (mude com a variável de ambiente BRDWGD_CACHE).
"""
from .api import mapa, ponto, serie_area
from .clima import anomalia, mann_kendall, normal, tendencia
from .extremos import (INDICES, chuva_persistente, dias_limiar, dias_sem_chuva, indices, limiar_percentil,
                       ondas_calor, ondas_frio)
from .areas import estados, municipios
from .config import CITACAO, VARIAVEIS
from .escala import ESCALAS, agregar, periodos
from .download import limpar_cache, tamanho_cache
from .figura import plotar

__version__ = "0.2.0"
__all__ = ["ponto", "mapa", "serie_area", "agregar", "periodos", "ESCALAS", "municipios", "estados", "plotar",
           "normal", "anomalia", "tendencia", "mann_kendall",
           "dias_sem_chuva", "chuva_persistente", "ondas_calor", "ondas_frio", "indices", "INDICES",
           "dias_limiar", "limiar_percentil", "limpar_cache", "tamanho_cache", "VARIAVEIS", "CITACAO"]
