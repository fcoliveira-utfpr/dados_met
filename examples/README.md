# Exemplos — notebooks por capítulo

Cada notebook pode ser aberto direto no Google Colab (botão no topo de cada um) e executado com
**Ambiente de execução → Executar tudo**. A biblioteca é instalada automaticamente, e os dados
são baixados sob demanda. Todos usam o mesmo cenário: **Santa Helena (PR)**, ponto
−24,86°, −54,33°, normal 1991–2020.

| Cap. | Notebook | Conteúdo | Funções |
|---|---|---|---|
| 0 | [00_introducao](00_introducao.ipynb) | o BR-DWGD, variáveis, citação, municípios e estados, cache | `VARIAVEIS`, `ESCALAS`, `CITACAO`, `estados`, `municipios`, `tamanho_cache`, `limpar_cache` |
| 1 | [01_ponto](01_ponto.ipynb) | série diária num ponto, climograma, célula × interpolação, pontos no litoral | `ponto` |
| 2 | [02_escalas_tempo](02_escalas_tempo.ipynb) | semanas, decêndios e meses; agregações; períodos incompletos; normal decendial | `periodos`, `agregar`, `escala=` |
| 3 | [03_series_area](03_series_area.ipynb) | médias de município, estado e Brasil; comparação com o ponto | `serie_area` |
| 4 | [04_mapas](04_mapas.ipynb) | mapas de estado, município e Brasil; suavização; agregações; 12 mapas mensais; exportação | `mapa`, `plotar` |
| 5 | [05_aplicacoes](05_aplicacoes.ipynb) | normal, anomalias, mapa de anomalia, tendência (Mann-Kendall/Sen), extremos (ETCCDI), P − ETo, chuva provável | `pandas` + `scipy` |
| 6 | [06_clima_extremos](06_clima_extremos.ipynb) | as análises do Cap. 5 como funções, em ponto e mapa; ondas de calor e de frio; dias sem chuva; chuva persistente; índices ETCCDI | `normal`, `anomalia`, `tendencia`, `ondas_calor`, `ondas_frio`, `dias_sem_chuva`, `chuva_persistente`, `indices`, `dias_limiar` |
| 7 | [07_aplicacoes_clima](07_aplicacoes_clima.ipynb) | aplicações: risco de geada por decêndio, safra de verão 2023/24, ranking de municípios por ondas de calor, tendência das ondas, mapas de aquecimento do Brasil, seca | as funções do Cap. 6 combinadas |

As fórmulas de cada etapa, com explicação e referências, estão em
[`docs/FORMULAS.md`](../docs/FORMULAS.md).

> Os notebooks gravam arquivos de exemplo em `examples/saidas/`, pasta ignorada pelo git.
