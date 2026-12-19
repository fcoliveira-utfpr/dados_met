# Fórmulas do `brdwgd` — Referência das Funções

Documentação matemática de cada etapa que a biblioteca aplica aos dados do BR-DWGD: a fórmula,
o significado de cada símbolo, a unidade e a referência. Para instalação e uso, veja o
[README](../README.md). Para exemplos executáveis, veja os [notebooks](../examples/README.md).

**Fonte dos dados:** Xavier, A. C., Scanlon, B. R., King, C. W., & Alves, A. I. (2022). New
improved Brazilian daily weather gridded data (1961–2020). *International Journal of
Climatology*, 42(16), 8390–8404. https://doi.org/10.1002/joc.7731 ·
[Site do BR-DWGD](https://sites.google.com/site/alexandrecandidoxavierufes/brazilian-daily-weather-gridded-data)

> ℹ️ **O que este documento cobre.** A biblioteca **não recalcula** as variáveis
> meteorológicas: a interpolação das estações e o cálculo da ETo (FAO-56) foram feitos pelos
> autores do BR-DWGD e estão descritos em Xavier et al. (2022). Aqui estão as operações que a
> biblioteca faz *sobre* a grade: decodificação, localização, interpolação, médias de área,
> agregação no tempo, climatologia (normal, anomalia, tendência) e índices de extremos.

> ⚠️ **Convenções.** Latitude $\varphi$ e longitude $\lambda$ em graus decimais (sul e oeste
> negativos). Índice de linha $i$ cresce de norte para sul e índice de coluna $j$ de oeste para
> leste. Datas são dias civis, e os intervalos incluem as duas pontas.

## Sumário

- [1. Decodificação dos valores](#1-decodificação-dos-valores)
- [2. Grade e localização do ponto](#2-grade-e-localização-do-ponto)
- [3. Interpolação bilinear](#3-interpolação-bilinear)
- [4. Grade fina e recorte dos mapas](#4-grade-fina-e-recorte-dos-mapas)
- [5. Média ponderada da área](#5-média-ponderada-da-área)
- [6. Agregação no tempo](#6-agregação-no-tempo)
- [7. Escalas de tempo: semana, decêndio e mês](#7-escalas-de-tempo-semana-decêndio-e-mês)
- [8. Análises dos exemplos (Capítulo 5)](#8-análises-dos-exemplos-capítulo-5)
- [9. Climatologia e extremos da biblioteca](#9-climatologia-e-extremos-da-biblioteca)
- [Referências](#referências)

---

## 1. Decodificação dos valores

Módulo `brdwgd.api` (`_decodificar`). Usado por todas as funções.

Os arquivos guardam inteiros compactos (int16 ou uint8), como o asset original no Google Earth
Engine. O valor físico é:

```math
v = b \cdot s + o
```

e $v$ é `NaN` quando $b$ é igual ao valor de "sem dado" ($b_{\text{fill}}$).

**Onde:**
- $b$ — valor bruto armazenado (inteiro)
- $s$ — `scale_factor`, lido dos atributos do próprio arquivo
- $o$ — `add_offset`, lido dos atributos do próprio arquivo
- $b_{\text{fill}}$ — `_FillValue`: −32768 para `pr`, `Tmax` e `Tmin` (int16); 0 para `Rs`, `RH`,
  `u2` e `ET` (uint8)

| Variável | Unidade | $s$ (arquivos diários) | $o$ |
|---|---|---|---|
| `pr` | mm | 0,00686666 | 225,0 |
| `Tmax`, `Tmin` | °C | 0,00106815 | 15,0 |
| `Rs` | MJ m⁻² | 0,15708661 | −0,057087 |
| `RH` | % | 0,39370079 | −0,393701 |
| `u2` | m s⁻¹ | 0,05905512 | −0,059055 |
| `ET` | mm | 0,05118110 | −0,0511811 |

O passo de quantização ($s$) é a resolução numérica do dado armazenado: por exemplo,
0,16 MJ m⁻² para `Rs` e 0,4 % para `RH`. Os arquivos mensais (`mensal-v1`) usam int16 com
$o = 0$ e $s$ próprio (0,1 mm para `pr`, 0,01 °C para as temperaturas).

---

## 2. Grade e localização do ponto

Módulo `brdwgd.grade` (`coords`, `indice`) e `brdwgd.api.ponto`.

### `coords()` — centros das células

A grade é regular em latitude e longitude (EPSG:4326), com 393 linhas e 391 colunas:

```math
\lambda_j = X_0 + \left(j + \tfrac{1}{2}\right)\Delta, \qquad
\varphi_i = Y_0 - \left(i + \tfrac{1}{2}\right)\Delta
```

**Onde:**
- $X_0 = -73{,}9°$ e $Y_0 = 5{,}4°$ — canto superior esquerdo (noroeste) da grade
- $\Delta = 0{,}09999847°$ — tamanho da célula (≈ 0,1°, ≈ 11,1 km na direção N–S)
- $i = 0, \ldots, 392$ e $j = 0, \ldots, 390$

### `indice(lat, lon)` — célula que contém o ponto

```math
i = \left\lfloor \frac{Y_0 - \varphi}{\Delta} \right\rfloor, \qquad
j = \left\lfloor \frac{\lambda - X_0}{\Delta} \right\rfloor
```

### Célula válida mais próxima

Se a célula $(i, j)$ não tem dado (mar, lagoa costeira, fora do Brasil), `ponto()` procura a
célula válida $k$ de menor distância, medida em graus:

```math
d_k = \sqrt{(\varphi_k - \varphi)^2 + (\lambda_k - \lambda)^2}
```

A célula é aceita se $d_k \le 0{,}25°$ e, nesse caso, a função emite um aviso com a distância
aproximada em quilômetros, $d_k \times 111$ km. Acima desse limite, ela gera um erro. O fator
de 111 km por grau é exato na direção N–S e superestima a distância na direção L–O por um fator
$1/\cos\varphi$ (cerca de 10 % a 25° S), o que basta para um aviso.

---

## 3. Interpolação bilinear

Módulo `brdwgd.grade` (`Bilinear`). Usada em `ponto(..., interpolar=True)` e em
`mapa(..., suavizar=True)`.

Para um ponto $(\varphi, \lambda)$ entre os centros de quatro células, sejam $y$ e $x$ as
posições fracionárias do ponto em unidades de célula, $y_0 = \lfloor y \rfloor$,
$x_0 = \lfloor x \rfloor$, e as distâncias relativas:

```math
t_y = y - y_0, \qquad t_x = x - x_0, \qquad 0 \le t_y, t_x < 1
```

Os pesos bilineares dos quatro cantos são:

```math
w_{00} = (1-t_y)(1-t_x), \quad w_{01} = (1-t_y)\,t_x, \quad
w_{10} = t_y\,(1-t_x), \quad w_{11} = t_y\,t_x
```

**Renormalização nas bordas.** Cantos sem dado ($m_k = 0$) recebem peso zero, e os demais
são renormalizados para somar 1:

```math
\tilde w_k = \frac{w_k\, m_k}{\sum_{l} w_l\, m_l}, \qquad
\hat v = \sum_{k} \tilde w_k\, v_k
```

**Onde:**
- $v_k$ — valor da célula $k$ (um dos quatro cantos)
- $m_k$ — 1 se a célula $k$ tem dado, 0 caso contrário
- $\hat v$ — valor interpolado; `NaN` se $\sum_l w_l m_l = 0$ (nenhum vizinho com dado)

Sem a renormalização, um ponto no litoral seria puxado para zero, ou ficaria `NaN`, por causa
das células de mar.

**Propriedade usada pela biblioteca.** Como $\hat v$ é uma combinação linear com pesos fixos no
tempo, interpolar e depois somar (ou tirar a média) no tempo dá o mesmo resultado que somar e
depois interpolar:

```math
\sum_t \hat v_t = \sum_k \tilde w_k \sum_t v_{k,t}
```

Por isso os mapas são agregados na grade original (rápido) e só então interpolados. Para `max` e
`min`, a igualdade não vale, e o mapa mostra a interpolação do máximo (ou mínimo) de cada célula.

**Referência:** Press et al. (2007), seção 3.6.

---

## 4. Grade fina e recorte dos mapas

Módulo `brdwgd.api.mapa` (`_resolucao_auto`).

### Resolução automática

Quando `resolucao=None`, o pixel da grade fina é escolhido pelo tamanho da área:

```math
r = \min\!\Big(\max\big(\operatorname{arred}(E/800,\ 4),\ 0{,}002\big),\ 0{,}05\Big)
```

**Onde:**
- $E = \max(\lambda_{\max} - \lambda_{\min},\ \varphi_{\max} - \varphi_{\min})$ — maior lado do
  retângulo que envolve a área, em graus
- $r$ — tamanho do pixel fino, em graus (≈ 800 pixels no maior lado, limitado entre 0,002° e
  0,05°)

### Recorte

Um pixel fino de centro $(\varphi_p, \lambda_p)$ entra no mapa se o centro está dentro do
polígono da área (Malha Municipal IBGE 2024, simplificada com tolerância de 0,005°). Os demais
pixels recebem `NaN`. Com `suavizar=False`, o mapa mostra as células originais que tocam a área
($f_c > 0$, ver §5).

---

## 5. Média ponderada da área

Módulos `brdwgd.areas` e `brdwgd.api` (`serie_area`, `attrs["media_area"]` de `mapa`).

### Fração da célula dentro da área

Para cada célula $c$ que toca o polígono $A$:

```math
f_c = \frac{\operatorname{área}(c \cap A)}{\operatorname{área}(c)}, \qquad 0 < f_c \le 1
```

calculada no plano latitude × longitude com a geometria original do IBGE (antes da
simplificação). Casos especiais:

- **Município sem nenhuma célula com dado** (pequeno ou costeiro): usa a célula válida mais
  próxima do centroide, com $f_c = 1$.
- **Brasil:** todas as células com dado, com $f_c = 1$.

### Média espacial

```math
\bar v = \frac{\sum_{c} f_c \cos\varphi_c \; v_c}{\sum_{c} f_c \cos\varphi_c}
```

A soma inclui só as células com $v_c$ finito.

**Onde:**
- $v_c$ — valor da célula $c$ (num dia, ou já agregado no período)
- $\cos\varphi_c$ — correção de área: numa grade regular em graus, a área de uma célula na
  esfera é proporcional ao cosseno da latitude do seu centro

Em `serie_area()`, a média espacial é calculada **a cada dia** e só depois agregada para a
escala pedida. Para soma e média, a ordem não altera o resultado. Para `max` e `min`, o
resultado é o máximo (ou mínimo) da série média, e não a média dos máximos de cada célula.

**Referência:** Snyder (1987), para a área de elementos de superfície na esfera.

---

## 6. Agregação no tempo

Módulos `brdwgd.escala` (`agregar_array`) e `brdwgd.api` (`_agregar_diario`, `_agregar_mensal`).

Para um período $P$ com $n$ dias e valores diários $v_d$:

| `agregacao` | Fórmula | Unidade de `pr`/`ET` |
|---|---|---|
| `"soma"` | $`\displaystyle S_P = \sum_{d \in P} v_d`$ | mm/período |
| `"media"` | $`\displaystyle \bar v_P = \frac{1}{n}\sum_{d \in P} v_d`$ | mm dia⁻¹ |
| `"max"` | $`\displaystyle \max_{d \in P} v_d`$ | mm dia⁻¹ |
| `"min"` | $`\displaystyle \min_{d \in P} v_d`$ | mm dia⁻¹ |
| padrão | soma para `pr` e `ET`; média para `Tmax`, `Tmin`, `Rs`, `RH`, `u2` | — |

Em cada célula, um dia sem dado torna a soma e a média do período `NaN`, enquanto o máximo e o
mínimo ignoram os dias sem dado. Na prática, a máscara do BR-DWGD é fixa, então as células com
dado têm todos os dias.

### Atalho pelos arquivos mensais

Em `mapa()` sem `escala`, quando o período cobre meses inteiros e a agregação é soma ou média, a
biblioteca usa os arquivos mensais em vez de ler cada dia. Sendo $M_m$ o valor mensal e $D_m$ o
número de dias do mês $m$:

```math
S = \begin{cases}
\sum_m M_m & \text{se } M_m \text{ é soma mensal (pr, ET)}\\[4pt]
\sum_m M_m\, D_m & \text{se } M_m \text{ é média mensal (demais)}
\end{cases}
\qquad
\bar v = \frac{S}{\sum_m D_m}
```

O resultado é o mesmo da agregação diária, a menos do arredondamento do empacotamento mensal
(§1).

---

## 7. Escalas de tempo: semana, decêndio e mês

Módulo `brdwgd.escala` (`periodos`, `agregar`). Os períodos **nunca atravessam a virada do
ano**, para serem comparáveis entre anos.

**Notação:** $J$ = dia do ano (1 a 365 ou 366), $\delta$ = dia do mês, $\mu$ = mês (1 a 12),
$N_a$ = dias do ano $a$ (365 ou 366), $D_\mu$ = dias do mês $\mu$.

### Semana (`"semanal"`, 52 por ano)

```math
p = \min\left(\left\lfloor \frac{J - 1}{7} \right\rfloor + 1,\ 52\right), \qquad
\text{início} = \text{1º/jan} + 7(p - 1)\ \text{dias}
```

```math
n_p = \begin{cases} 7 & p < 52 \\ N_a - 357 & p = 52 \quad (8 \text{ dias, ou } 9 \text{ em ano bissexto}) \end{cases}
```

### Decêndio (`"decendial"`, 36 por ano)

```math
k = \min\left(\left\lfloor \frac{\delta - 1}{10} \right\rfloor,\ 2\right), \qquad
p = 3(\mu - 1) + k + 1, \qquad
\text{início} = \text{dia } 1 + 10k \text{ do mês}
```

```math
n_p = \begin{cases} 10 & k = 0, 1 \quad (\text{dias } 1\text{–}10 \text{ e } 11\text{–}20)\\
D_\mu - 20 & k = 2 \quad (\text{dia } 21 \text{ ao fim do mês: } 8 \text{ a } 11 \text{ dias}) \end{cases}
```

### Mês (`"mensal"`, 12 por ano)

```math
p = \mu, \qquad n_p = D_\mu
```

### Períodos incompletos

Seja $n_{\text{obs}}$ o número de dias da série que caem no período $p$. O período é mantido
só se

```math
n_{\text{obs}} = n_p
```

a menos que `incompletos=True`. Assim, uma série que começa ou termina no meio de um período não
gera um total parcial, que não seria comparável aos demais.

**Referência:** o decêndio é a unidade de tempo usual no monitoramento agrometeorológico
(WMO, 2010).

---

## 8. Análises dos exemplos (Capítulo 5)

Estas análises estão no notebook [`05_aplicacoes.ipynb`](../examples/05_aplicacoes.ipynb),
escritas com `pandas` e `scipy`. Normal, anomalia, tendência e índices de extremos agora também
são funções da biblioteca, em ponto e em mapa (§9). A chuva provável (§8.6) continua só no
notebook.

### 8.1 Normal climatológica

Para o mês (ou decêndio) $m$, a normal é a média dos 30 anos do período de referência:

```math
\bar X_m = \frac{1}{30} \sum_{a = 1991}^{2020} X_{a,m}
```

**Onde:** $X_{a,m}$ — total (`pr`, `ET`) ou média (temperaturas) do período $m$ no ano $a$.

**Referência:** WMO (2017), que define 1991–2020 como a normal climatológica padrão atual.

### 8.2 Anomalias

```math
A = X - \bar X_m, \qquad
A_{\%} = 100\left(\frac{X}{\bar X_m} - 1\right), \qquad
Z = \frac{X - \bar X_m}{s_m}
```

**Onde:**
- $A$ — anomalia absoluta, na unidade da variável
- $A_{\%}$ — anomalia relativa (%), usada para a chuva
- $Z$ — anomalia padronizada, em desvios-padrão
- $s_m = \sqrt{\frac{1}{29}\sum_a (X_{a,m} - \bar X_m)^2}$ — desvio-padrão amostral dos 30 anos

No mapa de anomalia (§5.3 do notebook), $A_{\%}$ é calculada pixel a pixel, com
$\bar X$ = soma 1991–2020 ÷ 30.

### 8.3 Tendência: Mann-Kendall e declividade de Sen

**Estatística de Mann-Kendall** para uma série $x_1, \ldots, x_n$ em ordem cronológica:

```math
S = \sum_{i=1}^{n-1} \sum_{j=i+1}^{n} \operatorname{sgn}(x_j - x_i), \qquad
\operatorname{Var}(S) = \frac{n(n-1)(2n+5)}{18}
```

```math
Z = \begin{cases}
\dfrac{S - 1}{\sqrt{\operatorname{Var}(S)}} & S > 0\\[6pt]
0 & S = 0\\[2pt]
\dfrac{S + 1}{\sqrt{\operatorname{Var}(S)}} & S < 0
\end{cases}
\qquad
\tau = \frac{S}{n(n-1)/2}
```

O p-valor bilateral vem da distribuição normal de $Z$. O notebook usa
`scipy.stats.kendalltau(tempo, x)`, que calcula o mesmo teste com correção para empates.

**Declividade de Sen** (estimador de Theil-Sen):

```math
\beta = \operatorname{mediana}\left\{ \frac{x_j - x_i}{t_j - t_i} \ :\ i < j \right\}
```

com intervalo de confiança de 95% pelas ordens das declividades (`scipy.stats.theilslopes`). No
notebook, $\beta$ é multiplicada por 10 para dar a taxa por década.

**Referências:** Mann (1945); Kendall (1975); Theil (1950); Sen (1968).

### 8.4 Índices de extremos

Calculados por ano a partir da série diária. Os seis primeiros são definições do ETCCDI (Zhang
et al., 2011):

| Índice | Definição | Unidade |
|---|---|---|
| PRCPTOT | $`\sum pr_d`$ nos dias com $pr_d \ge 1$ mm | mm |
| R1mm | nº de dias com $pr_d \ge 1$ mm | dias |
| R20mm | nº de dias com $pr_d \ge 20$ mm | dias |
| Rx1day | $`\max_d pr_d`$ | mm |
| Rx5day | $`\max_d \sum_{k=0}^{4} pr_{d-k}`$ (maior soma em 5 dias consecutivos) | mm |
| CDD | maior sequência de dias consecutivos com $pr_d < 1$ mm | dias |
| Tmin ≤ 3 °C | nº de dias com $T_{\min} \le 3$ °C | dias |
| Tmax ≥ 35 °C | nº de dias com $T_{\max} \ge 35$ °C | dias |

Os dois últimos são limiares agronômicos escolhidos para o exemplo e não fazem parte do ETCCDI.
O primeiro indica risco de geada, porque a temperatura na relva costuma ficar alguns graus abaixo
da temperatura do abrigo. O segundo indica estresse térmico. O CDD é calculado dentro de cada
ano civil, então uma sequência seca que atravessa a virada do ano é dividida em duas.

### 8.5 Saldo chuva − evapotranspiração

```math
\Delta_p = \bar P_p - \overline{ETo}_p
```

**Onde:** $\bar P_p$ e $\overline{ETo}_p$ — médias 1991–2020 do decêndio $p$ (mm/decêndio). A
`ET` do BR-DWGD é a evapotranspiração de referência de Penman-Monteith FAO-56 (Allen et al.,
1998), calculada pelos autores da grade. Um saldo negativo indica que a chuva média não repõe a
demanda da atmosfera. Para incluir o armazenamento de água no solo, use o balanço hídrico de
Thornthwaite & Mather (1955).

### 8.6 Chuva provável (distribuição gama mista)

A chuva de um decêndio pode ser zero, então se usa uma distribuição **mista**: uma
probabilidade $q$ de decêndio seco e uma distribuição gama para os valores positivos.

```math
F(x) = q + (1 - q)\, G(x;\ \alpha, \beta), \qquad x \ge 0
```

```math
G(x;\ \alpha, \beta) = \int_0^x \frac{u^{\alpha-1}\, e^{-u/\beta}}{\beta^{\alpha}\,\Gamma(\alpha)}\, du
```

A **chuva provável** com probabilidade $P$ é o valor igualado ou superado em uma fração $P$ dos
anos, $\Pr(X \ge x_P) = P$, isto é, $F(x_P) = 1 - P$:

```math
x_P = \begin{cases}
0 & \text{se } q \ge 1 - P\\[4pt]
G^{-1}\!\left(\dfrac{1 - P - q}{1 - q};\ \alpha, \beta\right) & \text{caso contrário}
\end{cases}
```

**Onde:**
- $q$ — fração dos anos com o decêndio seco ($pr \le 0{,}1$ mm)
- $\alpha$ (forma) e $\beta$ (escala) — parâmetros da gama, estimados por máxima verossimilhança
  com os valores positivos (`scipy.stats.gamma.fit` com locação fixa em 0)
- $P = 0{,}75$ no exemplo: a chuva superada em 3 de cada 4 anos

A soma das chuvas prováveis dos 36 decêndios **não** é a chuva anual provável, porque cada
decêndio tem sua própria distribuição.

**Referências:** Thom (1958); Assis, Arruda & Pereira (1996).

---

## 9. Climatologia e extremos da biblioteca

Funções de `brdwgd.clima` e `brdwgd.extremos`. Os métodos seguem o ATBD do MapBiomas Atmosfera,
Coleção 2 (MapBiomas, 2026, §2.3), adaptados a dados **diários**: o MapBiomas trabalha com
campos mensais de ERA5-Land e GPM, e o BR-DWGD tem a série diária, então as métricas são
calculadas dia a dia e depois agregadas na escala pedida. Todas funcionam num ponto (a célula,
ou a interpolação bilinear com `interpolar=True`) ou em cada célula de 0,1° de uma área. No
mapa, o campo é calculado nas células originais e só depois suavizado (§4). A média da área
(§5) é a média espacial do campo final.

### 9.1 Temperatura média

O BR-DWGD não tem a temperatura média diária. A variável `Tmed` é calculada na leitura:

```math
T_{med,d} = \frac{T_{\max,d} + T_{\min,d}}{2}
```

### 9.2 Normal e desvio-padrão

Para o período $p$ do ano (mês, decêndio, semana, ano ou dia), com os $N$ anos da referência
$a = a_0, \ldots, a_1$ (padrão 1991–2020, $N = 30$):

```math
\bar X_p = \frac{1}{N} \sum_{a=a_0}^{a_1} X_{a,p}, \qquad
s_p = \sqrt{\frac{1}{N-1} \sum_{a=a_0}^{a_1} \left(X_{a,p} - \bar X_p\right)^2}
```

**Onde:** $X_{a,p}$ — o valor do período $p$ no ano $a$, agregado dos dias com a `agregacao`
pedida (padrão: soma para `pr` e `ET`, média para as demais; §6). Na escala diária, $p$ é o dia
do ano num calendário sem 29/fev (o 29/fev fica fora da normal e, nas anomalias, usa a normal de
28/fev). É a Eq. 2 do ATBD do MapBiomas, generalizada para qualquer escala.

### 9.3 Anomalias

As mesmas de §8.2, com $\bar X_p$ e $s_p$ da referência:
$A = X - \bar X_p$ (absoluta), $A_\% = 100\,(X/\bar X_p - 1)$ (relativa) e
$Z = (X - \bar X_p)/s_p$ (padronizada). A absoluta é a Eq. 1 do ATBD.

**Janela livre (`escala=None`).** Para um período $[t_0, t_1]$ de até um ano, que pode
atravessar a virada do ano (por exemplo, outubro a março), a normal é a média da **mesma janela
do calendário** em cada ano da referência. Se a janela atravessa o ano, ela vai de $t_0$ no ano
$a$ a $t_1$ no ano $a + 1$, para $a = a_0, \ldots, a_1 - 1$ ($N - 1$ janelas). Um 29/fev na
ponta da janela vira 28/fev nos anos não bissextos.

### 9.4 Tendência: Mann-Kendall com empates e intervalo de Sen

A estatística $S$ e $\tau$ são as de §8.3. A variância de $S$ tem correção para empates:

```math
\operatorname{Var}(S) = \frac{1}{18}\left[n(n-1)(2n+5) - \sum_{g} t_g (t_g - 1)(2 t_g + 5)\right]
```

**Onde:** $t_g$ — número de valores iguais no grupo de empate $g$. $Z$ usa a correção de
continuidade de §8.3, e o p-valor bilateral é $p = \operatorname{erfc}(|Z|/\sqrt{2})$. A
tendência é a declividade de Sen $\beta$ (§8.3) com $t$ em anos, multiplicada por 10 (unidade
por década). O intervalo de confiança de $\beta$ ao nível $1 - \alpha$ vem das declividades
ordenadas $Q_{(1)} \le \cdots \le Q_{(M)}$, com $M = n(n-1)/2$ (Gilbert, 1987):

```math
C = z_{1-\alpha/2} \sqrt{\operatorname{Var}(S)}, \qquad
M_1 = \frac{M - C}{2}, \qquad M_2 = \frac{M + C}{2}, \qquad
IC = \left[\,Q_{(M_1)},\ Q_{(M_2 + 1)}\,\right]
```

com $M_1$ e $M_2 + 1$ arredondados para o inteiro mais próximo. Os resultados de $\beta$, do IC e
de $\tau$ coincidem com os do `scipy.stats` (testes em `tests/`). Cada período do ano forma uma
série própria (por exemplo, os 30 valores de janeiro). Com `apenas_significativa=True`, a
tendência vira NaN onde $p > \alpha$, como no ATBD do MapBiomas (§2.3.5).

### 9.5 Dias sem chuva

```math
DSC = \sum_{d \in P} \mathbb{1}\left[pr_d < L\right], \qquad L = 1\ \text{mm (padrão)}
```

O MapBiomas conta os dias com 0 mm no GPM (ATBD §2.3.2). Na grade interpolada do BR-DWGD, um
valor de exatamente 0 é raro (a interpolação espalha chuva fraca), então o padrão é o dia seco
do ETCCDI ($pr < 1$ mm).

### 9.6 Chuva persistente

Com a soma móvel de $k$ dias que termina no dia $d$, $R_d = \sum_{i=0}^{k-1} pr_{d-i}$, um dia é
de chuva persistente se pertence a alguma janela com $R \ge L$:

```math
CP_d = \max_{j = d}^{d+k-1} \mathbb{1}\left[R_j \ge L\right], \qquad
DCP = \sum_{d \in P} CP_d
```

**Onde:** $k = 3$ dias e $L = 60$ mm (padrão), como no ATBD do MapBiomas (§2.3.3), adaptado do
ETCCDI (Karl et al., 1999). As janelas podem começar antes do período $P$ e terminar depois dele.

### 9.7 Ondas de calor e de frio

**Limiar.** Para cada dia do calendário $c = 1, \ldots, 365$ (sem 29/fev), o percentil $q$ de
todos os valores da referência numa janela de $w = 5$ dias centrada em $c$:

```math
\theta_c = Q_q\left\{ T_{a,\,c+k} : a = a_0, \ldots, a_1;\ k = -\tfrac{w-1}{2}, \ldots, \tfrac{w-1}{2} \right\}
```

com $T = T_{\max}$ e $q = 90$ para calor (WSDI) e $T = T_{\min}$ e $q = 10$ para frio (CSDI).
São $N \times w = 150$ valores por dia. Nas pontas do ano, a janela usa os dias do ano anterior
ou seguinte. O percentil é o de interpolação linear (`numpy.percentile`), arredondado a 0,01 °C.
Não se faz o *bootstrap* do ETCCDI dentro da referência, como no ATBD do MapBiomas.

**Dia de onda.** O dia $d$ é de onda se $T_d > \theta_{c(d)}$ (calor) ou $T_d < \theta_{c(d)}$
(frio) e faz parte de uma sequência de pelo menos $m = 6$ dias consecutivos nessa condição. O
29/fev usa $\theta$ de 28/fev.

**Métricas de cada período $P$** (ATBD do MapBiomas, §2.3.4):

| Métrica | Definição |
|---|---|
| `dias` | nº de dias de onda dentro de $P$ |
| `eventos` | nº de sequências cujo **último dia** está em $P$ (cada evento conta uma vez, no período em que termina) |
| `duracao_max` | maior duração desses eventos (NaN sem evento) |
| `duracao_media` | duração média desses eventos (NaN sem evento) |
| `qc` | algum evento de $P$ toca a borda dos dados lidos, então sua duração pode estar incompleta |

Os dados são lidos com 60 dias de margem antes e depois do período pedido, para que um evento
que atravessa a borda tenha a duração completa.

### 9.8 Índices de extremos (ETCCDI)

Calculados em cada período $P$ a partir dos dias de $P$ (Zhang et al., 2011):

| Índice | Definição | Unidade |
|---|---|---|
| PRCPTOT | $\sum pr_d$ com $pr_d \ge 1$ mm | mm |
| SDII | PRCPTOT / nº de dias com $pr_d \ge 1$ mm | mm dia⁻¹ |
| R1mm, R10mm, R20mm | nº de dias com $pr_d \ge$ 1, 10, 20 mm | dias |
| Rx1day | $\max_d pr_d$ | mm |
| Rx5day | $\max_d \sum_{i=0}^{4} pr_{d-i}$, com a janela terminando em $P$ | mm |
| CDD, CWD | maior sequência de dias com $pr_d < 1$ mm (CDD) ou $\ge 1$ mm (CWD), cortada nas bordas de $P$ | dias |
| TXx, TXn | maior e menor $T_{\max}$ | °C |
| TNx, TNn | maior e menor $T_{\min}$ | °C |
| SU | nº de dias com $T_{\max} > 25$ °C | dias |
| TR | nº de dias com $T_{\min} > 20$ °C | dias |
| FD | nº de dias com $T_{\min} < 0$ °C | dias |
| DTR | média de $T_{\max} - T_{\min}$ | °C |

`dias_limiar` conta os dias de $P$ com `variavel operador limiar` (`>`, `>=`, `<`, `<=`).

---

## Referências

- Allen, R. G., Pereira, L. S., Raes, D., & Smith, M. (1998). *Crop evapotranspiration:
  guidelines for computing crop water requirements* (FAO Irrigation and Drainage Paper 56).
  FAO.
- Assis, F. N., Arruda, H. V., & Pereira, A. R. (1996). *Aplicações de estatística à
  climatologia: teoria e prática*. Editora Universitária UFPel.
- Gilbert, R. O. (1987). *Statistical methods for environmental pollution monitoring*. Van
  Nostrand Reinhold.
- IBGE — Instituto Brasileiro de Geografia e Estatística. (2024). *Malha Municipal 2024*. IBGE.
- Karl, T. R., Nicholls, N., & Ghazi, A. (1999). CLIVAR/GCOS/WMO workshop on indices and
  indicators for climate extremes: workshop summary. *Climatic Change*, 42, 3–7.
  https://doi.org/10.1023/A:1005491526870
- Kendall, M. G. (1975). *Rank correlation methods* (4th ed.). Charles Griffin.
- Mann, H. B. (1945). Nonparametric tests against trend. *Econometrica*, 13(3), 245–259.
  https://doi.org/10.2307/1907187
- MapBiomas. (2026). *MapBiomas Atmosphere — Algorithm Theoretical Basis Document (ATBD),
  Collection 2*. https://github.com/mapbiomas/brazil-atmosphere
- Press, W. H., Teukolsky, S. A., Vetterling, W. T., & Flannery, B. P. (2007). *Numerical
  recipes: the art of scientific computing* (3rd ed.). Cambridge University Press.
- Sen, P. K. (1968). Estimates of the regression coefficient based on Kendall's tau. *Journal of
  the American Statistical Association*, 63(324), 1379–1389.
  https://doi.org/10.1080/01621459.1968.10480934
- Snyder, J. P. (1987). *Map projections: a working manual* (U.S. Geological Survey
  Professional Paper 1395). U.S. Government Printing Office.
- Theil, H. (1950). A rank-invariant method of linear and polynomial regression analysis.
  *Proceedings of the Koninklijke Nederlandse Akademie van Wetenschappen*, 53, 386–392, 521–525,
  1397–1412.
- Thom, H. C. S. (1958). A note on the gamma distribution. *Monthly Weather Review*, 86(4),
  117–122.
- Thornthwaite, C. W., & Mather, J. R. (1955). *The water balance* (Publications in
  Climatology, 8(1)). Drexel Institute of Technology.
- WMO — World Meteorological Organization. (2010). *Guide to agricultural meteorological
  practices* (WMO-No. 134). WMO.
- WMO — World Meteorological Organization. (2017). *WMO guidelines on the calculation of climate
  normals* (WMO-No. 1203). WMO.
- Xavier, A. C. *Brazilian Daily Weather Gridded Data (BR-DWGD)*, versão v_3.2.4 (1961–2025).
  https://sites.google.com/site/alexandrecandidoxavierufes/brazilian-daily-weather-gridded-data
- Xavier, A. C., Scanlon, B. R., King, C. W., & Alves, A. I. (2022). New improved Brazilian
  daily weather gridded data (1961–2020). *International Journal of Climatology*, 42(16),
  8390–8404. https://doi.org/10.1002/joc.7731
- Zhang, X., Alexander, L., Hegerl, G. C., Jones, P., Klein Tank, A., Peterson, T. C., Trewin,
  B., & Zwiers, F. W. (2011). Indices for monitoring changes in extremes based on daily
  temperature and precipitation data. *WIREs Climate Change*, 2(6), 851–870.
  https://doi.org/10.1002/wcc.147
