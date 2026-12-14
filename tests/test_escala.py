import numpy as np
import pandas as pd
import pytest

from brdwgd import agregar
from brdwgd.escala import agregar_array


@pytest.mark.parametrize("ano,ult_semana,dec_fev", [(2023, 8, 8), (2024, 9, 9)])
def test_periodos_fecham_o_ano(ano, ult_semana, dec_fev):
    d = pd.date_range(f"{ano}-01-01", f"{ano}-12-31")
    s = pd.Series(1.0, d, name="pr")
    for escala, n in (("semanal", 52), ("decendial", 36), ("mensal", 12)):
        a = agregar(s, escala)
        assert len(a) == n and a.sum() == len(d)
    assert agregar(s, "semanal").iloc[-1] == ult_semana
    assert agregar(s, "decendial").loc[f"{ano}-02-21"] == dec_fev


def test_agregacao_padrao_por_variavel():
    d = pd.date_range("2024-01-01", "2024-01-31")
    df = pd.DataFrame({"pr": 2.0, "Tmax": np.arange(31.0)}, index=d)
    a = agregar(df, "mensal")
    assert a.pr.iloc[0] == 62 and a.Tmax.iloc[0] == 15
    assert agregar(df, "mensal", {"Tmax": "max"}).Tmax.iloc[0] == 30


def test_periodos_incompletos():
    s = pd.Series(1.0, pd.date_range("2024-01-05", "2024-02-15"), name="pr")
    assert list(agregar(s, "decendial")) == [10, 11, 10]
    assert list(agregar(s, "decendial", incompletos=True)) == [6, 10, 11, 10, 5]


def test_array_3d():
    t, x = agregar_array(pd.date_range("2024-01-01", "2024-03-31"), np.ones((91, 2, 3)), "mensal", "soma")
    assert x.shape == (3, 2, 3) and list(x[:, 0, 0]) == [31, 29, 31]
