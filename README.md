# brdwgd — dados meteorológicos diários do Brasil (BR-DWGD, 1961–2025)

Biblioteca Python para usar o **BR-DWGD** (*Brazilian Daily Weather Gridded Data*, Xavier et al.,
2022) em qualquer **ponto** do Brasil ou como **mapa** e **série média** de um **município**, de
um **estado** ou do **país inteiro**, nas escalas **diária, semanal, decendial, mensal ou anual**,
sem conta no Google Earth Engine. Também calcula **normais, anomalias e tendências** e **índices
de extremos** (dias sem chuva, chuva persistente, ondas de calor e de frio, índices do ETCCDI),
tanto num ponto quanto em mapa.

Os dados ficam nas [releases deste repositório](https://github.com/fcoliveira-utfpr/dados_met/releases).
A biblioteca baixa só os arquivos necessários para cada consulta e os guarda em cache local, e
confere a integridade de cada arquivo (sha256).

> **Os dados não são meus.** O BR-DWGD foi produzido por Alexandre C. Xavier e colaboradores.
> Esta biblioteca só redistribui o conjunto em um formato prático para Python. Ao usar os dados,
> **cite o artigo original** (veja [Citação](#citação)). Para problemas com os dados em si
> (valores, método), consulte o [site oficial do BR-DWGD](https://sites.google.com/site/alexandrecandidoxavierufes/brazilian-daily-weather-gridded-data).
> Para problemas com a biblioteca, abra uma *issue* neste repositório.

### Como citar

**Dados (obrigatório):**

> Xavier, A. C., Scanlon, B. R., King, C. W., & Alves, A. I. (2022). New improved Brazilian
> daily weather gridded data (1961–2020). *International Journal of Climatology*, *42*(16),
> 8390–8404. https://doi.org/10.1002/joc.7731

> Xavier, A. C. *Brazilian Daily Weather Gridded Data (BR-DWGD)*, versão v_3.2.4 (1961–2025).
> https://sites.google.com/site/alexandrecandidoxavierufes/brazilian-daily-weather-gridded-data

**Biblioteca:**

> Oliveira, F. C. de. (2026). *brdwgd: dados meteorológicos diários em grade do Brasil
> (BR-DWGD, 1961–2025) em Python* (versão 0.2.1) [Software]. https://pypi.org/project/brdwgd/

Versões em ABNT e BibTeX estão na seção [Citação](#citação).

---

## Sumário

- [O conjunto de dados](#o-conjunto-de-dados)
- [Instalação](#instalação)
- [Início rápido](#início-rápido)
- [Funções](#funções)
  - [`ponto`: série num ponto](#ponto-série-num-ponto)
  - [`serie_area`: série média de município, estado ou Brasil](#serie_area-série-média-de-município-estado-ou-brasil)
  - [`mapa`: mapa ou cubo de uma área](#mapa-mapa-ou-cubo-de-uma-área)
  - [`normal`, `anomalia` e `tendencia`: climatologia](#normal-anomalia-e-tendencia-climatologia)
  - [Extremos: `dias_sem_chuva`, `chuva_persistente`, `ondas_calor`, `ondas_frio`, `indices`, `dias_limiar`](#extremos)
  - [`agregar` e `periodos`: escalas de tempo](#agregar-e-periodos-escalas-de-tempo)
  - [`municipios` e `estados`](#municipios-e-estados)
  - [`plotar`](#plotar)
  - [Cache: `tamanho_cache` e `limpar_cache`](#cache-tamanho_cache-e-limpar_cache)
  - [Constantes: `VARIAVEIS`, `ESCALAS`, `CITACAO`](#constantes-variaveis-escalas-citacao)
- [Escalas de tempo](#escalas-de-tempo)
- [Agregação](#agregação)
- [Recorte por área e média ponderada](#recorte-por-área-e-média-ponderada)
- [Suavização dos mapas](#suavização-dos-mapas)
- [Velocidade: o que é rápido e o que é lento](#velocidade-o-que-é-rápido-e-o-que-é-lento)
- [Exemplos](#exemplos)
- [Como os dados estão organizados](#como-os-dados-estão-organizados)
- [Notebooks e fórmulas](#notebooks-e-fórmulas)
- [Limitações e cuidados](#limitações-e-cuidados)
- [Citação](#citação)
- [Licença](#licença)

---

## O conjunto de dados

O BR-DWGD é uma grade diária de variáveis meteorológicas para todo o território brasileiro,
interpolada a partir de estações meteorológicas e pluviômetros. O método está descrito em
Xavier et al. (2022), e as versões e atualizações estão no
[site do BR-DWGD](https://sites.google.com/site/alexandrecandidoxavierufes/brazilian-daily-weather-gridded-data).

| Variável | Descrição | Unidade | Agregação padrão |
|---|---|---|---|
| `pr` | precipitação | mm | soma |
| `Tmax` | temperatura máxima do ar | °C | média |
| `Tmin` | temperatura mínima do ar | °C | média |
| `Rs` | radiação solar global | MJ m⁻² | média |
| `RH` | umidade relativa do ar | % | média |
| `u2` | velocidade do vento a 2 m | m s⁻¹ | média |
| `ET` | evapotranspiração de referência (FAO-56) | mm | soma |

| Característica | Valor |
|---|---|
| Período | 1961-01-01 a 2025-12-31 (diário) |
| Resolução espacial | 0,1° × 0,1° (≈ 11 km) |
| Extensão | Brasil (33,85° S a 5,35° N; 73,85° W a 34,85° W) |
| Grade | 391 × 393 células, EPSG:4326, 71 007 células com dado |
| Origem dos arquivos | asset `projects/ee-alexandrexavier/assets/BR-DWGD` do Google Earth Engine, exportado em dezembro de 2026 (versão v_3.2.4, segundo o site) |

O artigo de 2022 descreve a grade de 1961 a 2020. As versões posteriores estendem o período até
2025 e estão documentadas no site do BR-DWGD.

---

## Instalação

Requer Python ≥ 3.10.

```bash
# com suporte a figuras (matplotlib)
pip install "brdwgd[figuras]"

# só os dados
pip install brdwgd
```

Para a versão em desenvolvimento, direto do GitHub:

```bash
pip install "brdwgd[figuras] @ git+https://github.com/fcoliveira-utfpr/dados_met"
```

Dependências: `numpy`, `pandas`, `xarray`, `h5netcdf`, `h5py`, `pyarrow`, `shapely>=2`
(e `matplotlib` para `plotar`).

---

## Início rápido

```python
import brdwgd as bd

# Chuva e temperatura máxima diárias em Francisco Beltrão (PR), normal 1991–2020
df = bd.ponto(-25.70, -53.06, "1991-01-01", "2020-12-31", ["pr", "Tmax"])

# Os mesmos dados por decêndio (36 por ano)
dec = bd.ponto(-25.70, -53.06, "1991-01-01", "2020-12-31", ["pr", "Tmax"], escala="decendial")

# Chuva média mensal do Paraná
s = bd.serie_area("pr", "1991-01-01", "2020-12-31", area="estado", codigo="PR", escala="mensal")

# Mapa da chuva de janeiro de 2024 no Paraná
m = bd.mapa("pr", "2024-01-01", "2024-01-31", area="estado", codigo="PR")
bd.plotar(m)                    # figura pronta para artigo

# Normal 1991–2020, anomalia de 2024 e tendência da Tmax
n = bd.normal(["pr", "Tmax"], -25.70, -53.06)                                   # 12 meses
a = bd.anomalia("pr", "2024-01-01", "2024-12-31", area="estado", codigo="PR", tipo="relativa")
t = bd.tendencia("Tmax", "1991-01-01", "2020-12-31", area="estado", codigo="PR")

# Ondas de calor de 2024: num ponto, mês a mês, e em mapa
bd.ondas_calor("2024-01-01", "2024-12-31", -25.70, -53.06, escala="mensal")
oc = bd.ondas_calor("2024-01-01", "2024-12-31", area="estado", codigo="PR")
bd.plotar(oc["dias"])
```

---

## Funções

Todas as datas são strings `"AAAA-MM-DD"` e os intervalos incluem as duas pontas.

### `ponto`: série num ponto

```python
bd.ponto(lat, lon, inicio="1961-01-01", fim="2025-12-31", variaveis=None,
         interpolar=False, escala="diario", agregacao=None, incompletos=False) -> pandas.DataFrame
```

| Parâmetro | Descrição |
|---|---|
| `lat`, `lon` | coordenadas em graus decimais (WGS84/SIRGAS 2000); sul e oeste negativos |
| `inicio`, `fim` | período |
| `variaveis` | uma variável (`"pr"`) ou lista (`["pr", "Tmax"]`); padrão: as 7. Também aceita `"Tmed"` = (Tmax + Tmin)/2 |
| `interpolar` | `False`: valor da célula de 0,1° que contém o ponto (dado original). `True`: interpolação bilinear entre os 4 centros vizinhos |
| `escala` | `"diario"`, `"semanal"`, `"decendial"`, `"mensal"` ou `"anual"` (ver [Escalas de tempo](#escalas-de-tempo)) |
| `agregacao` | dentro de cada período: `None` (padrão de cada variável), `"soma"`, `"media"`, `"max"`, `"min"` ou um dict, por exemplo `{"Tmax": "max", "pr": "soma"}` |
| `incompletos` | `True` mantém os períodos cortados pelo início ou fim pedidos |

**Retorno:** um `DataFrame` com uma coluna por variável. Na escala diária, o índice se chama `data`.
Nas outras escalas, o índice se chama `inicio` e traz a data de início de cada período. Em
`df.attrs` ficam `lat`, `lon`, `lat_celula`, `lon_celula`, `interpolado`, `fonte` e `citacao`;
nas escalas agregadas, também `escala` e `periodos`.

Se o ponto cair numa célula sem dado (por exemplo, no litoral), a função usa a célula válida
mais próxima, até 0,25° de distância, e emite um aviso. A consulta baixa só o bloco de ≈2°×2° que
contém o ponto, com a série 1961–2025 inteira, então consultas seguintes na mesma região são
imediatas.

### `serie_area`: série média de município, estado ou Brasil

```python
bd.serie_area(variavel, inicio, fim, area="estado", codigo=None, uf=None,
              escala="diario", agregacao=None, incompletos=False) -> pandas.Series
```

Calcula a média espacial da área em cada dia, ponderada pela fração de cada célula dentro da área
e pelo cosseno da latitude. Depois agrega para a `escala` pedida. Os parâmetros `area`, `codigo`
e `uf` estão em [Recorte por área](#recorte-por-área-e-média-ponderada).

**Retorno:** uma `Series` com `attrs` `area`, `units`, `citacao` e, nas escalas agregadas,
`escala` e `periodos`.

### `mapa`: mapa ou cubo de uma área

```python
bd.mapa(variavel, inicio, fim, area="brasil", codigo=None, uf=None,
        agregacao="padrao", suavizar=True, resolucao=None,
        escala=None, incompletos=False) -> xarray.DataArray
```

| Parâmetro | Descrição |
|---|---|
| `variavel` | uma das 7 variáveis |
| `area`, `codigo`, `uf` | `"municipio"`, `"estado"` ou `"brasil"` (ver [Recorte por área](#recorte-por-área-e-média-ponderada)) |
| `agregacao` | `"padrao"` (soma para `pr`/`ET`, média para as demais), `"soma"`, `"media"`, `"max"`, `"min"`, ou `None` para o cubo diário |
| `escala` | `None`: um único mapa do período todo. `"semanal"`, `"decendial"`, `"mensal"`, `"anual"`: um mapa por período. `"diario"`: cubo diário |
| `suavizar` | `True`: interpolação bilinear para uma grade fina e recorte pelo contorno do IBGE. `False`: células originais de 0,1° |
| `resolucao` | tamanho do pixel da grade fina em graus; padrão automático, de 0,002° a 0,05° |
| `incompletos` | com `escala`: `True` mantém os períodos cortados pelo início ou fim |

**Retorno:**

| Chamada | Formato |
|---|---|
| `mapa(...)` (padrão) | 2D `(lat, lon)` |
| `mapa(..., escala="mensal")` | 3D `(time, lat, lon)`, com `time` = início de cada período |
| `mapa(..., agregacao=None)` | 3D `(time, lat, lon)` diário |

A latitude é decrescente (norte → sul) e `.values` devolve o array numpy. Em `.attrs` ficam
`variavel`, `nome`, `units`, `agregacao`, `escala`, `inicio`, `fim`, `area`, `codigo`,
`nome_area`, `suavizado`, `resolucao` e `citacao`. Nos mapas 2D, `attrs["media_area"]` traz a
média ponderada da área. Nos cubos 3D, essa média vem como a coordenada `media_area` ao longo de
`time`.

Quando o período cobre meses inteiros e a agregação é soma ou média, a função usa o arquivo
mensal pré-agregado, o que é muito mais rápido em períodos longos (por exemplo, a normal
1991–2020 de um estado). O mesmo vale para `escala="mensal"` e `escala="anual"`.

### `normal`, `anomalia` e `tendencia`: climatologia

As funções novas aceitam o local de duas formas: **`lat, lon`** (ponto → `pandas`) ou
**`area=, codigo=, uf=`** (mapa → `xarray`, recortado e suavizado como em `mapa`, com
`suavizar=` e `resolucao=`). Os métodos seguem o ATBD do MapBiomas Atmosfera, Coleção 2
(§2.3), adaptados para os dados diários do BR-DWGD. As fórmulas estão em
[FORMULAS.md §9](https://github.com/fcoliveira-utfpr/dados_met/blob/main/docs/FORMULAS.md#9-climatologia-e-extremos-da-biblioteca).

```python
bd.normal(variavel, lat=None, lon=None, *, area=None, codigo=None, uf=None, escala="mensal",
          agregacao=None, referencia=(1991, 2020), estatistica="media", interpolar=False,
          suavizar=True, resolucao=None)
bd.anomalia(variavel, inicio, fim, lat=None, lon=None, *, area=..., escala="mensal",
            tipo="absoluta", agregacao=None, referencia=(1991, 2020), incompletos=False, ...)
bd.tendencia(variavel, inicio, fim, lat=None, lon=None, *, area=..., escala="anual",
             agregacao=None, alfa=0.05, apenas_significativa=False, ...)
```

| Função | O que faz | Ponto | Mapa |
|---|---|---|---|
| `normal` | média (ou desvio-padrão, `estatistica="dp"`) de cada período do ano na `referencia` (padrão: normal da OMM, 1991–2020). `escala`: `"mensal"` (12), `"decendial"` (36), `"semanal"` (52), `"anual"` (1) ou `"diario"` (365, sem 29/fev) | `DataFrame` (índice `periodo`, uma coluna por variável; aceita lista de variáveis) | `DataArray (periodo, lat, lon)`; 2D com `escala="anual"` |
| `anomalia` | `tipo="absoluta"` (valor − normal), `"relativa"` (%, usual para chuva) ou `"padronizada"` (desvios-padrão). Com `escala=None`, compara o período inteiro (por exemplo, a safra de outubro a março) com a mesma janela do calendário em cada ano da referência | `DataFrame` com `valor`, `normal`, `anomalia` (e `dp`) | `DataArray (time, lat, lon)`, ou 2D com `escala=None` |
| `tendencia` | teste de Mann-Kendall e declividade de Sen, em unidade **por década**. Cada período do ano é testado separadamente: `escala="mensal"` dá a tendência de janeiro, de fevereiro, … | `DataFrame` com `n`, `tau`, `S`, `z`, `p_valor`, `tendencia`, `ic_inf`, `ic_sup`, `significativa` | `Dataset` com `tendencia`, `p_valor`, `tau`; em `attrs`, `tendencia_area` e `p_valor_area` (teste da média da área) |

```python
# normal decendial de chuva e Tmax num ponto
bd.normal(["pr", "Tmax"], -25.70, -53.06, escala="decendial")

# chuva da safra 2023/24 (out–mar) em relação à normal, em desvios-padrão, no Paraná
a = bd.anomalia("pr", "2023-10-01", "2024-03-31", area="estado", codigo="PR",
                escala=None, tipo="padronizada")
bd.plotar(a)                      # escala de cores simétrica em torno de zero

# tendência da temperatura média (°C/década), só onde é significativa a 5%
t = bd.tendencia("Tmed", "1991-01-01", "2020-12-31", area="brasil", apenas_significativa=True)
bd.plotar(t["tendencia"])
t.attrs["tendencia_area"], t.attrs["p_valor_area"]
```

`bd.mann_kendall(x, t)` também está disponível para testar qualquer série (ou matriz, coluna a
coluna). O `p_valor` sai da aproximação normal, com correção para empates e de continuidade
(como no `pymannkendall`). A declividade e o intervalo de confiança são iguais aos do
`scipy.stats.theilslopes`.

### Extremos

```python
bd.dias_sem_chuva(inicio, fim, lat=None, lon=None, *, area=..., escala=None, limiar=1.0, ...)
bd.chuva_persistente(inicio, fim, lat=None, lon=None, *, area=..., escala=None, limiar=60, janela=3, ...)
bd.ondas_calor(inicio, fim, lat=None, lon=None, *, area=..., escala=None, referencia=(1991, 2020),
               percentil=90, min_dias=6, janela=5, ...)
bd.ondas_frio(...)             # o mesmo com Tmin < percentil 10
bd.indices(inicio, fim, lat=None, lon=None, *, area=..., nomes=None, escala="anual", ...)
bd.dias_limiar(variavel, inicio, fim, lat=None, lon=None, *, limiar, operador=">=", area=..., escala=None, ...)
```

Com `escala=None` (padrão, exceto em `indices`), a função devolve **um valor para o período
`[inicio, fim]` inteiro**. Com `"semanal"`, `"decendial"`, `"mensal"` ou `"anual"`, devolve um
valor por período. Sequências e somas móveis também usam os dias logo antes e depois do período,
para não cortar um evento na borda.

| Função | Definição | Saída |
|---|---|---|
| `dias_sem_chuva` | dias com `pr < limiar` (padrão 1 mm, o dia seco do ETCCDI) | ponto: `Series`; mapa: `DataArray` |
| `chuva_persistente` | dias que pertencem a alguma janela de 3 dias consecutivos com soma ≥ 60 mm (MapBiomas Atmosfera, adaptado do ETCCDI) | idem |
| `ondas_calor` | dias com Tmax **acima do percentil 90** daquele dia do calendário (referência 1991–2020, janela de 5 dias centrada) que fazem parte de uma sequência de **≥ 6 dias** (WSDI do ETCCDI) | ponto: `DataFrame`; mapa: `Dataset` |
| `ondas_frio` | o mesmo com Tmin **abaixo do percentil 10** (CSDI do ETCCDI) | idem |
| `indices` | `PRCPTOT`, `SDII`, `R1mm`, `R10mm`, `R20mm`, `Rx1day`, `Rx5day`, `CDD`, `CWD`, `TXx`, `TXn`, `TNx`, `TNn`, `SU`, `TR`, `FD`, `DTR` (definições em `bd.INDICES`) | ponto: `DataFrame`; mapa: `Dataset` |
| `dias_limiar` | dias em que `variavel operador limiar`, por exemplo `Tmin <= 3` (risco de geada) ou `Tmax >= 35` (estresse térmico) | ponto: `Series`; mapa: `DataArray` |

**Ondas de calor e de frio** devolvem, em cada período:

| Coluna/variável | Significado |
|---|---|
| `dias` | dias de onda dentro do período |
| `eventos` | eventos que **terminam** no período. Um evento conta uma vez, no período em que acaba, mesmo que tenha começado no anterior |
| `duracao_max`, `duracao_media` | duração dos eventos que terminam no período (`NaN` se não houver evento) |
| `qc` | `True` se algum evento toca a borda dos dados lidos (início de 1961, fim de 2025 ou a margem de 60 dias) e pode estar incompleto |

No ponto, `escala="diario"` devolve Tmax (ou Tmin), o `limiar` de cada dia e as colunas `acima`,
`onda` e `duracao`, que mostram por que cada dia entrou ou não. O 29/fev fica fora do cálculo do
percentil e usa o limiar de 28/fev.

```python
# ondas de calor em 2024, mês a mês, num ponto
bd.ondas_calor("2024-01-01", "2024-12-31", -25.70, -53.06, escala="mensal")

# os dias da onda de setembro, com o limiar de cada dia
d = bd.ondas_calor("2024-09-01", "2024-09-30", -25.70, -53.06, escala="diario")
d[d.onda]

# mapa de dias de onda de calor no verão 2023/24 (limiar 1991–2020 pronto: rápido)
oc = bd.ondas_calor("2023-12-01", "2024-02-29", area="estado", codigo="PR")
bd.plotar(oc["dias"]); oc["dias"].attrs["media_area"]

# outra referência (1961–1990): o limiar é calculado na hora (mais lento, ver Velocidade)
oc61 = bd.ondas_calor("2024-01-01", "2024-12-31", area="estado", codigo="PR", referencia=(1961, 1990))

# índices ETCCDI anuais num ponto; Rx5day e CDD em mapa
bd.indices("1991-01-01", "2020-12-31", -25.70, -53.06)
bd.indices("2024-01-01", "2024-12-31", area="estado", codigo="PR", nomes=["Rx5day", "CDD"], escala=None)
```

Nos mapas com `escala`, a média da área de cada variável fica nas coordenadas
`media_area_<variável>` (por exemplo, `oc.media_area_dias`). Com `escala=None`, ela fica em
`oc["dias"].attrs["media_area"]`.

### `agregar` e `periodos`: escalas de tempo

```python
bd.agregar(obj, escala, agregacao=None, incompletos=False)   # Series/DataFrame diário → escala
bd.periodos(datas, escala)                                   # tabela de períodos de cada data
```

`agregar` aplica as regras de [Escalas de tempo](#escalas-de-tempo) a qualquer série diária
indexada por data, como uma série já baixada ou dados da sua própria estação.
`periodos` devolve, para cada data, `ano`, `periodo` (semana 1–52, decêndio 1–36, mês 1–12),
`inicio` e `n_dias` do período.

```python
df = bd.ponto(-25.70, -53.06, "2024-01-01", "2024-12-31", ["pr", "Tmax"])
sem = bd.agregar(df, "semanal")
sem.attrs["periodos"]           # ano, periodo, n_dias, n_obs de cada semana

bd.periodos(["2024-02-25"], "decendial")   # → ano 2024, periodo 6, início 2024-02-21, 9 dias
```

### `municipios` e `estados`

```python
bd.municipios(uf=None) -> DataFrame   # cod_ibge, nome, uf, cod_uf, area_km2, n_celulas
bd.estados()           -> DataFrame   # cod_uf, nome, uf, area_km2, n_celulas
```

Os limites vêm da Malha Municipal do IBGE de 2024. A coluna `n_celulas` diz quantas células do
BR-DWGD tocam a área, o que ajuda a avaliar se a resolução de 0,1° é adequada para um município
pequeno.

### `plotar`

```python
bd.plotar(m, ax=None, cmap=None, contorno=True, divisas="auto", barra=True, escala="auto",
          letra_painel=None, titulo=None, **kw) -> matplotlib Axes
```

Desenha um mapa 2D no estilo de figura de artigo, o mesmo de
[mudanca_climatica_br](https://github.com/fcoliveira-utfpr/mudanca_climatica_br): sem eixos nem
título, barra de cores horizontal abaixo do mapa com o rótulo "Variável (unidade)" e vírgula decimal,
seta norte e barra de escala em km no canto mais vazio do mapa, e contorno do IBGE. Cada variável tem
uma paleta padrão.

| parâmetro | o que faz |
|---|---|
| `divisas` | `"auto"`: divisas das UFs no mapa do Brasil e nenhuma nos demais; `"estados"`, `"municipios"` (municípios de um estado) ou `None` |
| `escala` | canto da seta norte e da escala: `"auto"`, `"ll"`, `"lr"`, `"ul"`, `"ur"` ou `None` |
| `letra_painel` | `"a"` escreve "(a)" no canto superior esquerdo, para figuras com vários painéis |
| `titulo` | `None` (sem título), `True` (área e período) ou um texto |
| `**kw` | vai para `imshow`, por exemplo `vmin`, `vmax` ou `norm` |

Para um cubo, selecione um período antes: `bd.plotar(c.isel(time=0))`. Requer `matplotlib`.

### Cache: `tamanho_cache` e `limpar_cache`

Os arquivos baixados ficam em `~/.cache/brdwgd`. Para usar outra pasta, como um disco externo ou
uma pasta compartilhada no servidor, defina a variável de ambiente `BRDWGD_CACHE`.

```python
bd.tamanho_cache()   # MB ocupados
bd.limpar_cache()    # apaga tudo; devolve os MB liberados
```

### Constantes: `VARIAVEIS`, `ESCALAS`, `CITACAO`

```python
bd.VARIAVEIS   # {"pr": {"nome": "precipitação", "units": "mm", ...}, ...}
bd.ESCALAS     # ("diario", "semanal", "decendial", "mensal", "anual")
bd.INDICES     # {"PRCPTOT": ("pr", "mm", "chuva total nos dias com pr ≥ 1 mm"), ...}
bd.CITACAO     # referência de Xavier et al. (2022), pronta para colar
```

---

## Escalas de tempo

Os períodos **nunca atravessam a virada do ano**. Assim, o decêndio 1 ou a semana 10 de 1975
cobrem os mesmos dias do calendário que em 2024, e anos diferentes podem ser comparados
diretamente.

| `escala` | Períodos por ano | Regra |
|---|---|---|
| `diario` | 365/366 | o próprio dia |
| `semanal` | 52 | blocos de 7 dias a partir de 1º/jan. A 52ª semana (a partir de 24/dez, ou 23/dez em ano bissexto) fica com o resto do ano: 8 dias, ou 9 em ano bissexto |
| `decendial` | 36 | 3 por mês: dias 1–10, 11–20 e 21 ao fim do mês. O 3º decêndio tem de 8 a 11 dias (fevereiro: 8 ou 9; meses de 31 dias: 11) |
| `mensal` | 12 | meses do calendário |
| `anual` | 1 | ano civil |

Também são aceitos sinônimos: `"semana"`, `"7d"`, `"decendio"`, `"10d"`, `"mes"`, `"ano"`.

**Períodos incompletos.** Se `inicio` ou `fim` cortam um período (por exemplo, a série começa em
5 de janeiro), esse período é descartado, porque uma soma de 6 dias não é comparável a uma de 10.
Use `incompletos=True` para mantê-lo. Nesse caso, `attrs["periodos"]` traz `n_dias` (dias do
período) e `n_obs` (dias de fato usados).

---

## Agregação

A agregação resume os valores **diários** dentro de cada período: o período todo em `mapa` sem
`escala`, ou cada semana, decêndio ou mês com `escala`.

| `agregacao` | Resultado | Uso típico |
|---|---|---|
| padrão | soma para `pr` e `ET`, média para as demais | totais de chuva e ET, médias de temperatura |
| `"soma"` | soma dos dias | chuva acumulada |
| `"media"` | média dos dias (para `pr`/`ET`, em mm dia⁻¹) | intensidade média |
| `"max"` | maior valor diário | chuva máxima diária, Tmax absoluta |
| `"min"` | menor valor diário | Tmin absoluta (risco de geada) |

Nas funções de série, o padrão é `agregacao=None`; em `mapa`, é `"padrao"`. Nos dois casos, a
regra é a da tabela.

---

## Recorte por área e média ponderada

| `area` | `codigo` | Exemplos |
|---|---|---|
| `"municipio"` | código IBGE de 7 dígitos, ou nome (acentos e maiúsculas são ignorados) | `4108403`, `"Francisco Beltrão"` |
| `"estado"` | sigla, código IBGE da UF ou nome | `"PR"`, `41`, `"Paraná"` |
| `"brasil"` | — | — |

Quando o nome do município se repete em mais de uma UF, informe `uf="PR"` ou use o código. A
mensagem de erro lista as opções.

A **média da área** (`serie_area` e `media_area` dos mapas) pondera cada célula pela fração da
célula que está dentro do polígono do IBGE e pelo cosseno da latitude, que corrige a área da
célula. Municípios muito pequenos, que não contêm nenhum centro de célula, usam as células
vizinhas.

---

## Suavização dos mapas

A grade de 0,1° gera mapas "pixelados", principalmente em municípios. Com `suavizar=True`
(padrão), o mapa é **interpolado de forma bilinear** para uma grade fina e **recortado pelo
contorno do IBGE**:

- **Resolução:** a grade fina é escolhida automaticamente conforme o tamanho da área: cerca de
  0,002° num município e até 0,05° no Brasil. Mude com `resolucao=`.
- **Bordas:** células sem dado (mar, fora do Brasil) entram com peso zero, e os demais pesos são
  renormalizados, para a borda não ficar vazia nem puxar o valor para zero.
- **Ordem das operações:** a interpolação é linear, então agregar no tempo antes ou depois de
  interpolar dá o mesmo resultado para soma e média.
- **Média da área:** `media_area` é sempre calculada nas células originais, não nos pixels
  interpolados.

Com `suavizar=False`, você recebe as células originais de 0,1° que tocam a área. Prefira essa
opção para análises estatísticas por célula.

A suavização melhora a leitura visual, mas **não aumenta a resolução real** do dado, que
continua sendo de ≈ 11 km.

---

## Velocidade: o que é rápido e o que é lento

Na primeira consulta, quase todo o tempo vai em **baixar** os arquivos. Depois, eles ficam no
cache e as consultas seguintes na mesma região ou período são rápidas. Tempos medidos numa
conexão doméstica (num Mac com 8 GB de RAM), com cache vazio salvo indicação:

| Consulta | De onde vêm os dados | Tempo medido |
|---|---|---|
| qualquer função num **ponto** | o tile de 2°×2° com a série 1961–2025 (2–11 MB por variável) | 1–30 s (o mais lento é a 1ª consulta da região) |
| `normal`/`anomalia`/`tendencia` mensal ou anual em mapa | arquivo mensal (≈ 60 MB por variável, uma vez) | 1–20 s |
| `normal`/`anomalia` decendial ou semanal 1991–2020 em mapa | release `clim-v1`, pronta (≈ 10–20 MB por variável) | município: 6 s; Brasil, 52 semanas: 16 s |
| `normal`/`anomalia` decendial, semanal ou diária com **outra `referencia`** ou **outra `agregacao`** em mapa | 30 arquivos anuais diários (7–40 MB cada) | ≈ 3 min (município, `pr`, cache vazio) |
| `ondas_calor`/`ondas_frio` em mapa, referência 1991–2020 e parâmetros padrão | limiar pronto da `clim-v1` + dados do período | estado: ≈ 20 s; Brasil, 1 ano: ≈ 40 s |
| `ondas_calor`/`ondas_frio` em mapa com **outra `referencia`, `percentil` ou `janela`** | dados diários da referência inteira, limiar calculado na hora | **estado: ≈ 10 s a 1 min; Brasil: baixa ≈ 2,4 GB de tiles e leva ≈ 15–20 min** |
| `indices`, `dias_sem_chuva`, `chuva_persistente`, `dias_limiar` em mapa | arquivos anuais ou tiles (a biblioteca escolhe o que baixa menos) | segundos (estado, 1 ano) a dezenas de minutos (Brasil, 30 anos) |

Nos extremos em mapa, a biblioteca compara o tamanho do que falta baixar nos **arquivos anuais**
(o Brasil inteiro, um ano por arquivo) com o dos **tiles** (a série inteira de cada bloco de 2°).
Para um período curto numa área grande, os anuais são melhores; para um período longo ou uma área
pequena, os tiles. Os dados diários lidos ficam limitados a ≈ 1,5 GB de memória: acima disso, a
leitura é feita por tiles, um bloco por vez.

Sem a release `clim-v1` (por exemplo, sem internet para baixá-la), tudo continua funcionando:
as normais e os limiares são calculados na hora, só que mais devagar. Os valores da `clim-v1`
diferem do cálculo na hora em no máximo 0,005 (arredondamento para 2 casas na gravação).

---

## Exemplos

### Normal climatológica decendial de chuva num ponto

```python
import brdwgd as bd

dec = bd.ponto(-25.70, -53.06, "1991-01-01", "2020-12-31", "pr", escala="decendial")
p = dec.attrs["periodos"]                       # ano, periodo (1–36), n_dias
normal = dec["pr"].groupby(p["periodo"]).mean() # chuva média de cada decêndio
print(normal.round(1))
```

### Chuva semanal de um município em 2024, com média e máximo diário

```python
tot = bd.serie_area("pr", "2024-01-01", "2024-12-31", "municipio", "Francisco Beltrão",
                    uf="PR", escala="semanal")                    # soma semanal
mx = bd.serie_area("pr", "2024-01-01", "2024-12-31", "municipio", 4108403,
                   escala="semanal", agregacao="max")             # maior chuva diária da semana
```

### Temperatura mínima absoluta mensal (risco de geada)

```python
tmin = bd.ponto(-26.23, -51.09, "2000-01-01", "2025-12-31", "Tmin",
                escala="mensal", agregacao="min")
tmin[tmin.index.month.isin([6, 7, 8])].describe()
```

### Doze mapas mensais de um estado

```python
import matplotlib.pyplot as plt

c = bd.mapa("pr", "2024-01-01", "2024-12-31", area="estado", codigo="PR", escala="mensal")
fig, axs = plt.subplots(3, 4, figsize=(16, 10))
for ax, t in zip(axs.flat, c.time.values):
    bd.plotar(c.sel(time=t), ax=ax, titulo=str(t)[:7], vmin=0, vmax=float(c.max()))
c.media_area.to_series()                      # chuva mensal média do estado
```

### Mapa da normal anual de evapotranspiração no Brasil

```python
m = bd.mapa("ET", "1991-01-01", "2020-12-31", area="brasil", agregacao="soma") / 30  # mm/ano
m.attrs["media_area"]
```

### Salvar os resultados

```python
df.to_csv("francisco_beltrao.csv")                 # séries → CSV/Excel
dec.to_excel("decendios.xlsx")
m.to_netcdf("mapa.nc")                             # mapas → NetCDF (abre no QGIS)
m.to_dataframe().dropna().to_csv("mapa.csv")       # mapa → tabela lat, lon, valor
```

### Agregar dados de uma estação própria

```python
import pandas as pd

est = pd.read_csv("minha_estacao.csv", index_col="data", parse_dates=True)  # colunas pr, Tmax...
bd.agregar(est, "decendial")   # mesmas regras e mesma agregação padrão do BR-DWGD
```

---

## Como os dados estão organizados

Os arquivos estão em cinco tipos de *release*, e a biblioteca escolhe sozinha quais usar:

| Release | Conteúdo | Usado por |
|---|---|---|
| `{var}-anual-v1` | 1 NetCDF por ano com o Brasil inteiro (≈ 7–40 MB) | `mapa` (períodos que não são meses inteiros), `serie_area`, extremos em mapa (períodos curtos) |
| `{var}-tiles-v1` | 1 NetCDF por bloco de 20 × 20 células (≈ 2° × 2°) com a série 1961–2025 | `ponto`, extremos em mapa (períodos longos) |
| `mensal-v1` | soma mensal (`pr`, `ET`) ou média mensal (demais) de cada variável | `mapa` (meses inteiros), `normal`, `anomalia`, `tendencia` (mensal/anual) |
| `clim-v1` | normais 1991–2020 (média e desvio-padrão, escalas semanal, decendial, mensal e anual) de cada variável e de `Tmed`; percentil 90 diário de Tmax e percentil 10 diário de Tmin (limiares das ondas) | `normal`, `anomalia`, `ondas_calor`, `ondas_frio` em mapa |
| `aux-v1` | grade, máscara de células válidas, municípios e UFs (IBGE 2024) com a fração de cada célula, `manifest.json` com o sha256 de cada arquivo | todos |

Os valores estão empacotados em int16/uint8 com `scale_factor` e `add_offset`, como no asset
original, e são decodificados para float32 com `NaN` fora do Brasil. Os scripts que geraram
tudo a partir do Google Earth Engine estão em [`scripts/`](https://github.com/fcoliveira-utfpr/dados_met/tree/main/scripts), e o plano do pipeline está
em [`PLANO.md`](https://github.com/fcoliveira-utfpr/dados_met/blob/main/PLANO.md). A `clim-v1` é gerada por
[`scripts/05_climatologia.py`](https://github.com/fcoliveira-utfpr/dados_met/blob/main/scripts/05_climatologia.py) com as próprias funções da biblioteca.

---

## Notebooks e fórmulas

- **[`examples/`](https://github.com/fcoliveira-utfpr/dados_met/blob/main/examples/README.md)**: oito notebooks, um por capítulo, com exemplos de todas
  as funções e gráficos. Cada um abre direto no Google Colab.

  | Cap. | Notebook | Conteúdo |
  |---|---|---|
  | 0 | [00_introducao](https://github.com/fcoliveira-utfpr/dados_met/blob/main/examples/00_introducao.ipynb) | variáveis, citação, municípios e estados, cache |
  | 1 | [01_ponto](https://github.com/fcoliveira-utfpr/dados_met/blob/main/examples/01_ponto.ipynb) | séries num ponto, climograma, interpolação |
  | 2 | [02_escalas_tempo](https://github.com/fcoliveira-utfpr/dados_met/blob/main/examples/02_escalas_tempo.ipynb) | semanas, decêndios, meses e agregações |
  | 3 | [03_series_area](https://github.com/fcoliveira-utfpr/dados_met/blob/main/examples/03_series_area.ipynb) | médias de município, estado e Brasil |
  | 4 | [04_mapas](https://github.com/fcoliveira-utfpr/dados_met/blob/main/examples/04_mapas.ipynb) | mapas, suavização, mapas mensais, exportação |
  | 5 | [05_aplicacoes](https://github.com/fcoliveira-utfpr/dados_met/blob/main/examples/05_aplicacoes.ipynb) | normal, anomalia, tendência, extremos, chuva provável (com `pandas`/`scipy`) |
  | 6 | [06_clima_extremos](https://github.com/fcoliveira-utfpr/dados_met/blob/main/examples/06_clima_extremos.ipynb) | `normal`, `anomalia`, `tendencia`, ondas de calor e de frio, índices de extremos, em ponto e mapa |
  | 7 | [07_aplicacoes_clima](https://github.com/fcoliveira-utfpr/dados_met/blob/main/examples/07_aplicacoes_clima.ipynb) | aplicações: geada, safra de verão, ondas de calor por município, aquecimento no Brasil, seca |

- **[`docs/FORMULAS.md`](https://github.com/fcoliveira-utfpr/dados_met/blob/main/docs/FORMULAS.md)**: todas as fórmulas usadas pela biblioteca
  (decodificação, grade, interpolação bilinear, média ponderada da área, agregação, definição de
  semana e decêndio, normal, anomalia, Mann-Kendall, ondas de calor e de frio, índices de
  extremos), com explicação e referências.

---

## Limitações e cuidados

- **É um dado interpolado, não uma medição.** Cada célula representa a média de ≈ 11 km × 11 km,
  estimada a partir das estações mais próximas. Em regiões com poucas estações (boa parte da
  Amazônia e do Centro-Oeste, sobretudo nas décadas de 1960–1980), a incerteza é maior. Para
  avaliar a qualidade em cada região, veja Xavier et al. (2022).
- **Extremos locais são suavizados.** A interpolação tende a reduzir picos de chuva diária e a
  aumentar o número de dias com chuva fraca em relação a uma estação. Isso afeta, por exemplo,
  índices como a contagem de dias secos. Por isso `dias_sem_chuva` usa um limiar de 1 mm, e não
  0 mm como no MapBiomas Atmosfera, que usa o GPM: na grade, um dia com exatamente 0 mm é raro.
  Use os índices para comparar anos e regiões, não como valores de projeto.
- **Ondas de calor e de frio** dependem de um limiar relativo (percentil da própria grade). Por
  isso não são afetadas por um viés constante, mas a suavização reduz a variabilidade diária e
  pode encurtar os eventos em relação a uma estação.
- **Municípios pequenos.** Veja `n_celulas` em `bd.municipios()`. Com 1 ou 2 células, o valor
  do município é praticamente o de uma célula vizinha.
- **Tendências de longo prazo.** A rede de estações mudou ao longo do tempo. Antes de interpretar
  uma tendência como mudança climática, confira a documentação das versões no site do BR-DWGD.
- **Versão dos dados.** Os arquivos refletem o asset do GEE em dezembro de 2026 (v_3.2.4). Se
  o BR-DWGD for atualizado, os resultados podem diferir dos obtidos diretamente da fonte.

---

## Citação

### Dados (obrigatório)

Ao usar estes dados em trabalhos, relatórios ou publicações, cite o artigo do BR-DWGD:

> Xavier, A. C., Scanlon, B. R., King, C. W., & Alves, A. I. (2022). New improved Brazilian
> daily weather gridded data (1961–2020). *International Journal of Climatology*, *42*(16),
> 8390–8404. https://doi.org/10.1002/joc.7731

Em ABNT:

> XAVIER, A. C.; SCANLON, B. R.; KING, C. W.; ALVES, A. I. New improved Brazilian daily weather
> gridded data (1961–2020). **International Journal of Climatology**, v. 42, n. 16,
> p. 8390–8404, 2022. DOI: https://doi.org/10.1002/joc.7731.

e, recomendado, o site com as versões e atualizações do conjunto:

> Xavier, A. C. *Brazilian Daily Weather Gridded Data (BR-DWGD)*. Disponível em:
> https://sites.google.com/site/alexandrecandidoxavierufes/brazilian-daily-weather-gridded-data.
> Versão v_3.2.4 (1961–2025).

```bibtex
@article{xavier2022brdwgd,
  author  = {Xavier, Alexandre C. and Scanlon, Bridget R. and King, Carey W. and Alves, Aline I.},
  title   = {New improved {Brazilian} daily weather gridded data (1961--2020)},
  journal = {International Journal of Climatology},
  year    = {2022},
  volume  = {42},
  number  = {16},
  pages   = {8390--8404},
  doi     = {10.1002/joc.7731}
}

@misc{xavier_brdwgd_site,
  author       = {Xavier, Alexandre C.},
  title        = {Brazilian Daily Weather Gridded Data ({BR-DWGD}), versão v\_3.2.4},
  howpublished = {\url{https://sites.google.com/site/alexandrecandidoxavierufes/brazilian-daily-weather-gridded-data}},
  note         = {Dados diários 1961--2025}
}
```

A referência do artigo também fica disponível no código, em `bd.CITACAO` e em `attrs["citacao"]`
de cada resultado.

### Limites territoriais

> IBGE — Instituto Brasileiro de Geografia e Estatística. *Malha Municipal 2024*. Rio de Janeiro:
> IBGE, 2024.

### Esta biblioteca

Se a biblioteca ajudou no seu trabalho, cite-a **junto com** o artigo dos dados acima
(Xavier et al., 2022). A biblioteca não substitui a citação dos dados.

> Oliveira, F. C. de. (2026). *brdwgd: dados meteorológicos diários em grade do Brasil
> (BR-DWGD, 1961–2025) em Python* (versão 0.2.1) [Software]. https://pypi.org/project/brdwgd/

Em ABNT:

> OLIVEIRA, F. C. de. **brdwgd**: dados meteorológicos diários em grade do Brasil (BR-DWGD,
> 1961–2025) em Python. Versão 0.2.1. [S. l.], 2026. Biblioteca Python. Disponível em:
> https://pypi.org/project/brdwgd/.

```bibtex
@software{oliveira2026brdwgd,
  author  = {Oliveira, Fabrício Correia de},
  title   = {brdwgd: dados meteorológicos diários em grade do {Brasil} ({BR-DWGD}, 1961--2025) em {Python}},
  year    = {2026},
  version = {0.2.1},
  url     = {https://pypi.org/project/brdwgd/},
  note    = {Código-fonte: \url{https://github.com/fcoliveira-utfpr/dados_met}}
}
```

No GitHub, o botão **"Cite this repository"** (gerado a partir de
[`CITATION.cff`](https://github.com/fcoliveira-utfpr/dados_met/blob/main/CITATION.cff)) fornece
a mesma referência em APA e BibTeX.

---

## Licença

O **código** desta biblioteca é distribuído sob a licença MIT. Os **dados** do BR-DWGD pertencem
aos seus autores (Xavier et al.) e são redistribuídos aqui apenas para facilitar o acesso. Sempre
cite a fonte original.
