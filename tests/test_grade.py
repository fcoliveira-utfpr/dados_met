import numpy as np
import pytest

from brdwgd import config
from brdwgd.grade import Bilinear, coords, indice


def test_indice_centros():
    lat, lon = coords()
    for i, j in [(0, 0), (200, 150), (config.ALTURA - 1, config.LARGURA - 1)]:
        assert indice(lat[i], lon[j]) == (i, j)


def test_indice_fora():
    with pytest.raises(ValueError):
        indice(10.0, -50.0)


def test_bilinear_reproduz_plano():
    lat = np.array([-25.0, -25.1, -25.2])
    lon = np.array([-53.0, -52.9, -52.8])
    la, lo = np.meshgrid(lat, lon, indexing="ij")
    campo = 2 * la + 3 * lo           # campo linear: bilinear deve reproduzir exatamente
    pts_lat, pts_lon = np.array([-25.05, -25.17]), np.array([-52.93, -52.81])
    b = Bilinear(lat, lon, np.ones((3, 3), bool), pts_lat, pts_lon)
    np.testing.assert_allclose(b(campo), 2 * pts_lat + 3 * pts_lon, rtol=1e-5)


def test_bilinear_ignora_sem_dado():
    lat, lon = np.array([0.0, -0.1]), np.array([0.0, 0.1])
    campo = np.array([[1.0, 1.0], [1.0, 999.0]])
    ok = np.array([[True, True], [True, False]])
    b = Bilinear(lat, lon, ok, np.array([-0.05]), np.array([0.05]))
    assert b(campo)[0] == pytest.approx(1.0)


def test_bilinear_linear_no_tempo():
    rng = np.random.default_rng(0)
    lat, lon = np.array([0.0, -0.1, -0.2]), np.array([0.0, 0.1, 0.2])
    cubo = rng.random((5, 3, 3)).astype("float32")
    b = Bilinear(lat, lon, np.ones((3, 3), bool), np.array([-0.07, -0.15]), np.array([0.03, 0.18]))
    np.testing.assert_allclose(b(cubo).sum(0), b(cubo.sum(0)), rtol=1e-5)
