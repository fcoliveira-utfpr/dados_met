"""Download com cache local e conferência de sha256 pelo manifest.json da release aux."""
from __future__ import annotations

import hashlib
import json
import shutil
import sys
import time
import urllib.error
import urllib.request
from functools import lru_cache
from pathlib import Path

from . import config


def _baixar(url: str, destino: Path, tentativas: int = 4) -> None:
    tmp = destino.with_suffix(destino.suffix + ".parcial")
    for i in range(tentativas):
        try:
            with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as f:
                shutil.copyfileobj(r, f, length=1 << 20)
            tmp.replace(destino)
            return
        except urllib.error.HTTPError as e:
            if e.code == 404:
                raise FileNotFoundError(f"não encontrado: {url}") from None
            erro = e
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            erro = e
        time.sleep(2 * 2 ** i)
    tmp.unlink(missing_ok=True)
    raise ConnectionError(f"falha ao baixar {url}: {erro}")


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


@lru_cache(maxsize=1)
def manifest() -> dict:
    """{tag: {nome: {size, sha256}}}; vazio se ainda não publicado (então não há conferência)."""
    p = config.pasta_cache() / config.TAG_AUX / "manifest.json"
    if not p.exists() or time.time() - p.stat().st_mtime > 7 * 86400:
        p.parent.mkdir(parents=True, exist_ok=True)
        try:
            _baixar(f"{config.URL_BASE}/{config.TAG_AUX}/manifest.json", p)
        except (FileNotFoundError, ConnectionError):
            if not p.exists():
                return {}
    return json.loads(p.read_text())


def arquivo(tag: str, nome: str, verboso: bool = True) -> Path:
    """Caminho local do asset `nome` da release `tag`, baixando se não estiver no cache."""
    destino = config.pasta_cache() / tag / nome
    if destino.exists():
        return destino
    destino.parent.mkdir(parents=True, exist_ok=True)
    if verboso:
        print(f"baixando {tag}/{nome}…", file=sys.stderr, flush=True)
    _baixar(f"{config.URL_BASE}/{tag}/{nome}", destino)
    esperado = manifest().get(tag, {}).get(nome, {}).get("sha256")
    if esperado and _sha256(destino) != esperado:
        destino.unlink()
        raise IOError(f"{tag}/{nome}: sha256 não confere — tente de novo")
    return destino


def limpar_cache() -> float:
    """Apaga todos os arquivos baixados; devolve os MB liberados."""
    p = config.pasta_cache()
    mb = sum(f.stat().st_size for f in p.rglob("*") if f.is_file()) / 1e6
    shutil.rmtree(p, ignore_errors=True)
    manifest.cache_clear()
    return mb


def tamanho_cache() -> float:
    """MB ocupados pelo cache."""
    return sum(f.stat().st_size for f in config.pasta_cache().rglob("*") if f.is_file()) / 1e6
