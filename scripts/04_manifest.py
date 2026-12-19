"""Gera manifest.json (nome, tamanho e sha256 de todos os assets) e sobe para a release aux-v1.

A biblioteca usa o manifest para conferir cada download. Rode de novo sempre que publicar arquivos.
"""
import json
import subprocess
import sys
import tempfile
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
exp = import_module("01_exportar_anual")
tm = import_module("03_tiles_mensal")


def main():
    tags = [f"{v}-{tipo}-{exp.VERSAO}" for v in exp.VARIAVEIS for tipo in ("anual", "tiles")]
    tags += [f"mensal-{exp.VERSAO}", f"aux-{exp.VERSAO}", f"clim-{exp.VERSAO}"]
    man = {}
    for tag in tags:
        try:
            a = tm.assets(tag, exp.REPO)
        except RuntimeError:
            print(f"{tag}: release não existe — pulando")
            continue
        man[tag] = {n: {"size": d["size"], "sha256": (d.get("digest") or "").removeprefix("sha256:")}
                    for n, d in sorted(a.items()) if n != "manifest.json"}
        print(f"{tag}: {len(man[tag])} arquivos, {sum(x['size'] for x in man[tag].values()) / 1e9:.2f} GB")
    arq = Path(tempfile.mkdtemp()) / "manifest.json"
    arq.write_text(json.dumps(man, indent=1))
    subprocess.run(["gh", "release", "upload", f"aux-{exp.VERSAO}", str(arq), "--repo", exp.REPO,
                    "--clobber"], check=True)
    print(f"manifest.json ({arq.stat().st_size / 1e3:.0f} KB) enviado")
    arq.unlink()


if __name__ == "__main__":
    main()
