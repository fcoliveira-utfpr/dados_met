"""Testes offline de clima.py e extremos.py (dados sintéticos; api.ponto substituído)."""
import numpy as np
import pandas as pd
import pytest

from brdwgd import agregar, clima, extremos as ex
from brdwgd.clima import mann_kendall
from brdwgd.escala import dia365, periodos


# ----------------------------------------------------------------------------- escala anual / dia365
def test_escala_anual():
    s = pd.Series(1.0, pd.date_range("2023-01-01", "2024-12-31"), name="pr")
    a = agregar(s, "anual")
    assert list(a) == [365, 366]
    assert list(agregar(pd.Series(1.0, pd.date_range("2023-03-01", "2024-12-31"), name="pr"), "anual")) == [366]
    assert periodos(["2024-07-01"], "anual")["n_dias"].iloc[0] == 366


def test_dia365():
    d = pd.to_datetime(["2023-02-28", "2024-02-29", "2024-03-01", "2023-03-01", "2024-12-31"])
    assert list(dia365(d)) == [59, 59, 60, 60, 365]


# ----------------------------------------------------------------------------- Mann-Kendall / Sen
def test_mann_kendall_igual_scipy():
    stats = pytest.importorskip("scipy.stats")
    rng = np.random.default_rng(1)
    t = np.arange(1980, 2020)
    y = 0.03 * (t - 1980) + rng.normal(size=len(t))
    r = mann_kendall(y[:, None], t)
    sen = stats.theilslopes(y, t)
    assert np.isclose(r["sen"][0], sen.slope)
    assert np.isclose(r["sen_inf"][0], sen.low_slope) and np.isclose(r["sen_sup"][0], sen.high_slope)
    assert np.isclose(r["tau"][0], stats.kendalltau(t, y).statistic)


def test_mann_kendall_empates_e_nan():
    x = np.array([1, 2, 2, 3, 3, 3, 4, 5], float)
    n = len(x)
    var_sem = n * (n - 1) * (2 * n + 5) / 18
    corr = (2 * 1 * 9 + 3 * 2 * 11) / 18          # grupos de 2 e de 3 empatados
    r = mann_kendall(np.c_[x, x * np.nan], np.arange(n))
    assert np.isclose(r["var_S"][0], var_sem - corr)
    assert np.isnan(r["sen"][1]) and np.isnan(r["p"][1])
    assert r["p"][0] < 0.01 and r["sen"][0] > 0


def test_mann_kendall_varias_colunas():
    t = np.arange(30)
    x = np.stack([t * 0.1, -t * 0.2, np.zeros(30) + 1], 1)
    r = mann_kendall(x, t)
    np.testing.assert_allclose(r["sen"], [0.1, -0.2, 0.0], atol=1e-12)
    assert r["p"][2] == 1.0


# ----------------------------------------------------------------------------- anomalia
def test_calcular_anomalia():
    assert clima._calcular_anomalia(12.0, 10.0, 2.0, "absoluta") == 2
    assert np.isclose(clima._calcular_anomalia(12.0, 10.0, 2.0, "relativa"), 20)
    assert clima._calcular_anomalia(12.0, 10.0, 2.0, "padronizada") == 1
    assert np.isnan(clima._calcular_anomalia(1.0, 0.0, 1.0, "relativa"))


def test_janelas_de_referencia():
    j = clima._anos_ref_janela(pd.Timestamp("2023-10-01"), pd.Timestamp("2024-03-31"), (1991, 2020))
    assert j[0] == (pd.Timestamp("1991-10-01"), pd.Timestamp("1992-03-31")) and len(j) == 29
    j = clima._anos_ref_janela(pd.Timestamp("2024-02-01"), pd.Timestamp("2024-02-29"), (1991, 1992))
    assert j == [(pd.Timestamp("1991-02-01"), pd.Timestamp("1991-02-28")),
                 (pd.Timestamp("1992-02-01"), pd.Timestamp("1992-02-29"))]
    with pytest.raises(ValueError):
        clima._anos_ref_janela(pd.Timestamp("2023-01-01"), pd.Timestamp("2024-06-30"), (1991, 2020))


# ----------------------------------------------------------------------------- sequências
def test_corridas_e_comprimento():
    b = np.array([0, 1, 1, 0, 1, 1, 1, 0], bool)
    assert list(ex._corridas(b)) == [0, 1, 2, 0, 1, 2, 3, 0]
    assert list(ex._comprimento(b)) == [0, 2, 2, 0, 3, 3, 3, 0]
    assert list(ex._corridas(b, [0, 5])) == [0, 1, 2, 0, 1, 1, 2, 0]   # reinicia no dia 5


def test_limiar_percentil_ingenuo():
    rng = np.random.default_rng(0)
    d = pd.date_range("1999-12-25", "2002-01-10")
    x = rng.normal(25, 3, len(d)).astype("float32")
    L = ex.limiar_percentil(d, x[:, None], (2000, 2001), 90, 5)[:, 0]
    s = pd.Series(x, d)
    s = s[~((d.month == 2) & (d.day == 29))]
    for k in (1, 59, 60, 200, 365):
        pool = []
        for y in (2000, 2001):
            i = np.flatnonzero((s.index.year == y) & (dia365(s.index) == k))[0]
            pool += list(s.values[i - 2:i + 3])
        assert np.isclose(L[k - 1], round(float(np.percentile(pool, 90)), 2), atol=1e-4)


# ----------------------------------------------------------------------------- ondas e índices (ponto falso)
@pytest.fixture
def ponto_falso(monkeypatch):
    dados = {}

    def falso(lat, lon, inicio, fim, variaveis, interpolar=False, *a, **k):
        df = dados["df"].loc[inicio:fim, list(variaveis)]
        df.attrs = dict(lat_celula=lat, lon_celula=lon)
        return df

    monkeypatch.setattr(ex.api, "ponto", falso)
    monkeypatch.setattr(ex.api, "_datas", lambda a, b: (pd.Timestamp(a), pd.Timestamp(b)))
    return dados


def test_ondas_calor(ponto_falso):
    d = pd.date_range("1961-01-01", "1964-12-31")
    rng = np.random.default_rng(3)
    tmax = 25 + rng.uniform(-0.5, 0.5, len(d))
    s = pd.Series(tmax, d)
    s["1963-03-10":"1963-03-16"] += 10    # 7 dias: onda
    s["1963-08-01":"1963-08-05"] += 10    # 5 dias: não é onda
    s["1963-12-29":"1964-01-04"] += 10    # 7 dias atravessando o ano: conta em janeiro de 1964
    ponto_falso["df"] = pd.DataFrame({"Tmax": s.astype("float32")})
    kw = dict(lat=-25.0, lon=-50.0, referencia=(1961, 1962))   # referência sem os eventos
    m = ex.ondas_calor("1963-01-01", "1964-12-31", escala="mensal", **kw)
    assert m.loc["1963-03-01", "dias"] == 7 and m.loc["1963-03-01", "eventos"] == 1
    assert m.loc["1963-03-01", "duracao_max"] == 7
    assert m.loc["1963-08-01", "dias"] == 0
    assert m.loc["1963-12-01", "dias"] == 3 and m.loc["1963-12-01", "eventos"] == 0
    assert m.loc["1964-01-01", "dias"] == 4 and m.loc["1964-01-01", "eventos"] == 1
    assert m.loc["1964-01-01", "duracao_max"] == 7
    assert np.isnan(m.loc["1963-08-01", "duracao_max"])
    tot = ex.ondas_calor("1963-01-01", "1963-12-31", **kw)
    assert tot["dias"].iloc[0] == 10 and tot["eventos"].iloc[0] == 1
    dia = ex.ondas_calor("1963-03-01", "1963-03-31", escala="diario", **kw)
    assert dia["onda"].sum() == 7 and (dia.loc[dia.onda, "duracao"] == 7).all()


def test_indices_e_chuva(ponto_falso):
    d = pd.date_range("2000-01-01", "2001-12-31")
    pr = np.zeros(len(d))
    pr[[10, 11, 12, 13, 14]] = [5, 30, 30, 2, 40]          # jan/2000
    ponto_falso["df"] = pd.DataFrame({"pr": pr.astype("float32"),
                                      "Tmax": np.float32(30), "Tmin": np.float32(15)}, index=d)
    r = ex.indices("2000-01-01", "2000-12-31", -25.0, -50.0)
    assert r["PRCPTOT"].iloc[0] == 107 and r["R1mm"].iloc[0] == 5 and r["R20mm"].iloc[0] == 3
    assert r["Rx1day"].iloc[0] == 40 and r["Rx5day"].iloc[0] == 107
    assert r["CDD"].iloc[0] == 366 - 15 and r["CWD"].iloc[0] == 5
    assert r["SU"].iloc[0] == 366 and r["TR"].iloc[0] == 0 and r["DTR"].iloc[0] == 15
    # janelas de 3 dias com soma ≥ 60: (10,11,12)=65, (11,12,13)=62, (12,13,14)=72 → dias 10–14
    cp = ex.chuva_persistente("2000-01-01", "2000-12-31", -25.0, -50.0)
    assert cp.iloc[0] == 5
    sec = ex.dias_sem_chuva("2000-01-01", "2000-01-31", -25.0, -50.0)
    assert sec.iloc[0] == 26
    tmin = ex.dias_limiar("Tmin", "2000-01-01", "2000-01-31", -25.0, -50.0, limiar=15, operador="<=")
    assert tmin.iloc[0] == 31
