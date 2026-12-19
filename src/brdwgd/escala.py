"""Agregação temporal: diário → semanal, decendial, mensal ou anual.

Os períodos nunca atravessam o ano, então são comparáveis entre anos:

    semanal    52 semanas a partir de 1º/jan; as 51 primeiras têm 7 dias e a 52ª fica com o resto
               do ano (8 dias, ou 9 em ano bissexto).
    decendial  3 por mês (36 por ano): dias 1–10, 11–20 e 21–fim do mês (8 a 11 dias).
    mensal     meses do calendário.
    anual      ano civil (1º/jan a 31/dez).

A agregação padrão de cada variável é soma para pr e ET e média para as demais
(config.VARIAVEIS[...]["agg_mensal"]).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import config

ESCALAS = ("diario", "semanal", "decendial", "mensal", "anual")
AGREGACOES = ("soma", "media", "max", "min")
_SINONIMOS = {"diaria": "diario", "dia": "diario", "d": "diario",
              "semana": "semanal", "7d": "semanal", "s": "semanal",
              "decendio": "decendial", "decêndio": "decendial", "10d": "decendial",
              "mes": "mensal", "mês": "mensal", "m": "mensal",
              "ano": "anual", "a": "anual", "anual": "anual"}


def _escala(e: str) -> str:
    e = _SINONIMOS.get(str(e).lower(), str(e).lower())
    if e not in ESCALAS:
        raise ValueError(f"escala {e!r} inválida; use uma de {ESCALAS}")
    return e


def agregacao_padrao(var) -> str:
    """'soma' para pr e ET, 'media' para as demais (e para nomes desconhecidos)."""
    return config.VARIAVEIS.get(var, {}).get("agg_mensal", "media")


def periodos(datas, escala: str) -> pd.DataFrame:
    """Para cada data: ano, nº do período no ano (semana 1–52, decêndio 1–36, mês 1–12, ano 1),
    data de início e nº de dias do período."""
    escala = _escala(escala)
    d = pd.DatetimeIndex(datas)
    ano, mes, dia = d.year.values, d.month.values, d.day.values
    dias_ano = np.where(d.is_leap_year, 366, 365)
    if escala == "diario":
        p, ini, n = d.day_of_year.values, d, np.ones(len(d), int)
    elif escala == "semanal":
        p = np.minimum((d.day_of_year.values - 1) // 7 + 1, 52)
        ini = pd.to_datetime(pd.DataFrame({"year": ano, "month": 1, "day": 1})) + pd.to_timedelta(7 * (p - 1), "D")
        n = np.where(p < 52, 7, dias_ano - 357)
    elif escala == "decendial":
        k = np.minimum((dia - 1) // 10, 2)
        p = (mes - 1) * 3 + k + 1
        ini = pd.to_datetime(pd.DataFrame({"year": ano, "month": mes, "day": 1 + 10 * k}))
        n = np.where(k < 2, 10, d.days_in_month.values - 20)
    elif escala == "mensal":
        p = mes
        ini = pd.to_datetime(pd.DataFrame({"year": ano, "month": mes, "day": 1}))
        n = d.days_in_month.values
    else:
        p = np.ones(len(d), int)
        ini = pd.to_datetime(pd.DataFrame({"year": ano, "month": 1, "day": 1}))
        n = dias_ano
    return pd.DataFrame({"ano": ano, "periodo": p, "inicio": pd.DatetimeIndex(ini), "n_dias": n},
                        index=d)


def agregar_array(datas, x: np.ndarray, escala: str, agregacao: str, incompletos: bool = False):
    """Agrega o eixo 0 de `x` (datas diárias, em ordem e sem falhas).

    Devolve (tabela dos períodos, array agregado). Períodos cortados pelo início/fim da série são
    descartados, a menos que incompletos=True.
    """
    if agregacao not in AGREGACOES:
        raise ValueError(f"agregacao deve ser uma de {AGREGACOES}")
    tab = periodos(datas, escala)
    chave = tab["inicio"].values
    corte = np.r_[0, np.flatnonzero(chave[1:] != chave[:-1]) + 1]
    n_obs = np.diff(np.r_[corte, len(chave)])
    x = np.asarray(x)
    if agregacao in ("soma", "media"):
        out = np.add.reduceat(x, corte, axis=0)
        if agregacao == "media":
            out = out / n_obs.reshape((-1,) + (1,) * (x.ndim - 1))
    else:
        out = (np.fmax if agregacao == "max" else np.fmin).reduceat(x, corte, axis=0)
    tab = tab.iloc[corte].reset_index(drop=True).assign(n_obs=n_obs)
    if not incompletos:
        ok = (tab["n_obs"] == tab["n_dias"]).values
        tab, out = tab[ok].reset_index(drop=True), out[ok]
    return tab, out


def agregar(obj, escala: str, agregacao=None, incompletos: bool = False):
    """Agrega uma Series ou um DataFrame diário (de ponto() ou serie_area()) para outra escala
    ('semanal', 'decendial', 'mensal' ou 'anual').

    agregacao   None = padrão de cada variável (soma para pr/ET, média para as outras);
                'soma' | 'media' | 'max' | 'min' para todas; ou dict {coluna: agregação}.
    incompletos True mantém os períodos cortados pelo início/fim da série.

    O índice do resultado é a data de início do período; as colunas 'ano', 'periodo' e 'n_dias'
    ficam em .attrs['periodos'].
    """
    escala = _escala(escala)
    serie = isinstance(obj, pd.Series)
    df = obj.to_frame() if serie else obj
    if escala == "diario":
        return obj
    cols, tab = {}, None
    for c in df.columns:
        a = agregacao.get(c, agregacao_padrao(c)) if isinstance(agregacao, dict) else (
            agregacao or agregacao_padrao(c))
        tab, cols[c] = agregar_array(df.index, df[c].to_numpy("float64"), escala, a, incompletos)
    out = pd.DataFrame(cols, index=pd.DatetimeIndex(tab["inicio"], name="inicio"))
    attrs = dict(obj.attrs) | dict(escala=escala,
                                   periodos=tab.drop(columns="inicio").set_index(out.index))
    if serie:
        out = out.iloc[:, 0].rename(obj.name)
    out.attrs = attrs
    return out


def dia365(datas) -> np.ndarray:
    """Dia do ano num calendário sem 29/fev (1–365); 29/fev recebe o número de 28/fev (59)."""
    d = pd.DatetimeIndex(datas)
    doy = d.day_of_year.values.copy()
    pos = d.is_leap_year & ((d.month > 2) | ((d.month == 2) & (d.day == 29)))
    doy[np.asarray(pos)] -= 1
    doy[np.asarray((d.month == 2) & (d.day == 29))] = 59
    return doy
