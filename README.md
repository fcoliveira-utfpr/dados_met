# brdwgd — dados meteorológicos diários do Brasil (BR-DWGD, 1961–2025)

Biblioteca Python para baixar o **BR-DWGD** (Brazilian Daily Weather Gridded Data, Xavier et al.)
para um **ponto** (lat/lon) ou como **mapa** de um **município**, **estado** ou do **Brasil**,
sem precisar de conta no Google Earth Engine. Os dados ficam nas
[releases deste repositório](https://github.com/fcoliveira-utfpr/dados_met/releases) e a
biblioteca baixa só o necessário, guardando em cache.

| Variável | Descrição | Unidade |
|---|---|---|
| `pr` | precipitação | mm |
| `Tmax`, `Tmin` | temperatura máxima e mínima do ar | °C |
| `Rs` | radiação solar global | MJ m⁻² |
| `RH` | umidade relativa | % |
| `u2` | velocidade do vento a 2 m | m s⁻¹ |
| `ET` | evapotranspiração de referência (FAO-56) | mm |

Diário, 1961-01-01 a 2025-12-31, grade de 0,1° (~11 km).

## Instalação

```bash
pip install "brdwgd[figuras] @ git+https://github.com/fcoliveira-utfpr/dados_met"
```

## Uso

```python
import brdwgd as bd

# Série diária num ponto → pandas.DataFrame
df = bd.ponto(lat=-25.70, lon=-53.06, inicio="1991-01-01", fim="2020-12-31",
              variaveis=["pr", "Tmax", "Tmin"])
df_interp = bd.ponto(-25.70, -53.06, variaveis="pr", interpolar=True)   # bilinear entre 4 células

# Mapa → xarray.DataArray (lat, lon); .values dá o numpy array
m = bd.mapa("pr", "2024-01-01", "2024-12-31", area="estado", codigo="PR")             # chuva anual
m = bd.mapa("Tmax", "2024-01-01", "2024-01-31", area="municipio", codigo=4108403,
            agregacao="media")                                                     # pelo código IBGE
m = bd.mapa("pr", "1991-01-01", "2020-12-31", area="municipio",
            codigo="Francisco Beltrão", uf="PR", agregacao="media")                # pelo nome
m = bd.mapa("ET", "2023-01-01", "2023-12-31", area="brasil")
m.attrs["media_area"]          # média da área ponderada pela fração de cada célula

bd.plotar(m)                   # figura com contorno do IBGE

# Cubo diário (time, lat, lon)
c = bd.mapa("pr", "2024-01-01", "2024-01-10", area="municipio", codigo=4108403, agregacao=None)

# Série diária da média de uma área
s = bd.serie_area("pr", "2024-01-01", "2024-12-31", area="estado", codigo="RS")

bd.municipios(uf="PR")         # códigos e nomes (Malha Municipal IBGE 2024)
bd.tamanho_cache(); bd.limpar_cache()
```

### Agregação (`agregacao=`)

`"soma"` (padrão), `"media"`, `"max"` ou `"min"` dos valores **diários** do período, ou `None`
para o cubo diário. Para `pr` e `ET`, `"media"` dá mm/dia. Quando o período cobre meses
inteiros, soma e média usam o arquivo mensal (rápido); caso contrário, os arquivos anuais.

### Suavização (`suavizar=`)

Por padrão o mapa é **interpolado de forma bilinear** da grade de 0,1° para uma grade fina
(0,002° a 0,05°, conforme o tamanho da área; mude com `resolucao=`) e recortado pelo contorno
do IBGE. Células sem dado (mar, fora do Brasil) entram com peso zero e os pesos são
renormalizados, para a borda não ficar sem valor. Com `suavizar=False` você recebe as células
originais de 0,1° que tocam a área.

## Como os dados estão organizados

| Release | Conteúdo | Usado por |
|---|---|---|
| `{var}-anual-v1` | 1 NetCDF por ano, Brasil inteiro (≈7–40 MB) | `mapa` (dias), `serie_area` |
| `{var}-tiles-v1` | 1 NetCDF por bloco de 20×20 células (~2°×2°) com a série 1961–2025 | `ponto` |
| `mensal-v1` | soma (pr, ET) ou média mensal de cada variável | `mapa` (meses inteiros) |
| `aux-v1` | grade, máscaras de município/UF (IBGE 2024), `manifest.json` (sha256) | todos |

Os valores estão empacotados em int16/uint8 com `scale_factor`/`add_offset` (o xarray
decodifica sozinho). Os scripts que geraram tudo, a partir do asset
`projects/ee-alexandrexavier/assets/BR-DWGD` no Google Earth Engine, estão em `scripts/`.

## Citação

Ao usar estes dados, cite o trabalho original:

> Xavier, A. C., Scanlon, B. R., King, C. W., & Alves, A. I. (2022). New improved Brazilian
> daily weather gridded data (1961–2020). *International Journal of Climatology*, 42(16),
> 8390–8404. https://doi.org/10.1002/joc.7731

Limites municipais e estaduais: IBGE, Malha Municipal 2024.
