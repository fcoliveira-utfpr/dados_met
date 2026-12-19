# Plano — BR-DWGD (GEE) → GitHub Releases → biblioteca Python

Fonte: `projects/ee-alexandrexavier/assets/BR-DWGD` (Xavier et al.), diário, 1961-01-01 a 2025-12-31.
Variáveis: `pr`, `Tmax`, `Tmin`, `Rs`, `RH`, `u2`, `ET`.
Projeto GEE: `mapbiomas-brazil`.
Repositório único: `fcoliveira-utfpr/dados_met` — código (pipeline + biblioteca) no branch `main`, dados nas *releases*.

## 1. Formatos de armazenamento

| Uso | Formato | Release (tag) |
|---|---|---|
| Mapa (área × intervalo curto) | 1 NetCDF por variável × ano, Brasil inteiro | `pr-anual-v1`, `Tmax-anual-v1`, … |
| Ponto (lat/lon × série longa) | 1 NetCDF por variável × tile 2°×2°, série 1961–2025 | `pr-tiles-v1`, … |
| Mapa de período longo | Agregado mensal (soma p/ pr e ET, média p/ demais), 1 arquivo por variável | `mensal-v1` |
| Auxiliares | grade, máscaras de município/estado, `manifest.json` | `aux-v1` |

- Valores brutos **int16** com `scale_factor`/`add_offset` nos atributos (o xarray decodifica sozinho), compressão zlib.
- Nome dos tiles: canto SW, ex. `pr_t_S26_W054.nc`.
- `manifest.json`: para cada arquivo → url, sha256, tamanho, bbox, período.

### Escala e offset (valor = bruto × scale + offset)

| Banda | Scale | Offset | Unidade |
|---|---|---|---|
| Rs | 0.15708661 | -0.057087 | MJ m-2 |
| u2 | 0.05905512 | -0.059055 | m s-1 |
| Tmax | 0.00106815 | 15.0 | °C |
| Tmin | 0.00106815 | 15.0 | °C |
| RH | 0.39370079 | -0.393701 | % |
| pr | 0.00686666 | 225.0 | mm |
| ET | 0.05118110 | -0.0511811 | mm |

## 2. Resultado da etapa 0 (inspeção do asset)

- `ImageCollection` única, 23 741 imagens (1961-01-01 a 2025-12-31), 1 imagem/dia com as 7 bandas.
- Grade 391 × 393, pixel 0,09999847°, origem (-73,9; 5,4), EPSG:4326; 71 007 pixels válidos (máscara fixa).
- `pr`, `Tmax`, `Tmin`: int16, sem dado = -32768 (chuva zero = -32767).
- `Rs`, `RH`, `u2`, `ET`: uint8, sem dado = 0.
- Mantidos os tipos nativos nos NetCDF. Piloto 1961: pr = 18,8 MB, RH = 7,3 MB; ~20–60 s/ano no GEE.

## 2b. Estimativa de tamanho

- Grade 0,1° ≈ 400 × 400 px; 23 741 dias.
- Anual: ~117 MB bruto → ~20–70 MB comprimido; 7 × 65 = 455 arquivos.
- Tiles: ~200–250 por variável, ~5–10 MB cada.
- Total: ~40–60 GB. Limites GitHub: < 2 GiB por arquivo, ~1000 assets por release.

## 3. Pipeline (GitHub Actions — nada fica no computador local)

Autenticação GEE por *service account* (projeto Cloud registrado p/ uso não comercial), chave em *secret* `GEE_SA_KEY`.
Estado retomável em `estado.json` (o que já subiu com sha256).

- **Fase A — anuais** (matriz variável × década): para cada mês, `ee.data.computePixels(... toBands(), NUMPY_NDARRAY)` (~10 MB < 48 MB) → monta o ano → NetCDF → `gh release upload` → confere sha256 → apaga.
- **Fase B — tiles** (job por variável): baixa os 65 anuais da release para o runner (3–5 GB), processa por faixas de 2° de latitude, sobe tiles, apaga.
- **Fase C — mensais**: a partir dos anuais.
- **Fase D — auxiliares**: máscaras IBGE via `geobr` com fração de célula (`cod_ibge, i, j, frac`).

Os mesmos scripts rodam localmente com `--cleanup` (pico ~1 GB em disco na fase A).

## 4. API da biblioteca

```python
import brdwgd as bd

df = bd.ponto(lat=-25.70, lon=-53.06, inicio="1991-01-01", fim="2020-12-31",
              variaveis=["pr", "Tmax", "Tmin"])                       # pandas.DataFrame

m = bd.mapa("pr", "2024-01-01", "2024-01-31", area="municipio", codigo=4125506, agregacao="soma")
m = bd.mapa("Tmax", "2024-01-01", "2024-03-31", area="estado", codigo="PR", agregacao="media")
m = bd.mapa("ET", "1991-01-01", "2020-12-31", area="brasil", agregacao="soma")
m = bd.mapa("pr", "2024-01-01", "2024-01-10", area="brasil", agregacao=None)  # (tempo, lat, lon)
```

- Retorna `xarray.DataArray` (`.values` → numpy).
- Meses inteiros + agregação → usa `mensal`; senão → anuais. Recorte pela bbox, NaN fora da área.
- Cache em `~/.cache/brdwgd` com hash do manifest (`pooch`); `bd.limpar_cache()`.
- Dependências: xarray, netCDF4, numpy, pandas, requests, pooch.

## 5. Etapas

0. [x] Inspecionar o asset (`scripts/00_inspecionar_asset.py`): estrutura, bandas, projeção, dtype, nodata, fórmula de escala.
1. [ ] Service account + secret no repositório.
2. [x] Fase A piloto (`scripts/01_exportar_anual.py`): pr 1961 publicado em `pr-anual-v1`; 30 valores conferidos com o GEE.
3. [x] Fase A completa (455 arquivos, 8,7 GB, 13/12/2026) e Fase D (`aux-v1`, IBGE 2024). [x] Fases B (7 × 222 tiles, 8,4 GB) e C (`mensal-v1`, 0,42 GB) e manifest.json, 13/12/2026.
4. [x] Biblioteca `brdwgd` (src/brdwgd): ponto(), mapa() com suavização bilinear, serie_area(), plotar(). [ ] PyPI.
5. [x] Climatologia e extremos (v0.2.0, a partir do ATBD do MapBiomas Atmosfera, Col. 2): escala anual, Tmed,
   normal(), anomalia(), tendencia() (Mann-Kendall/Sen), dias_sem_chuva(), chuva_persistente(), ondas_calor(),
   ondas_frio() (WSDI/CSDI), indices() (ETCCDI), dias_limiar(); ponto e mapa.
   Fase E: release `clim-v1` (`scripts/05_climatologia.py`) com normais 1991–2020 (semanal, decendial, mensal,
   anual; média e dp) e limiares diários P90 Tmax / P10 Tmin.

## 6. Atenção

- Citar Xavier et al. (2022) no README e no atributo `references`; avisar/pedir permissão ao autor para redistribuir.
- Considerar espelho no Zenodo (DOI + backup).
- Retry com backoff nos requests ao GEE.
- A release rascunho `v1.0` existente pode ser descartada em favor das tags acima.
