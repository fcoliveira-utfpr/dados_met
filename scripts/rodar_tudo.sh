#!/bin/bash
# Roda a Fase A completa e retoma sozinho em caso de falha (até 5 rodadas).
# caffeinate -i impede o Mac de dormir enquanto roda.
cd "$(dirname "$0")/.."
for rodada in 1 2 3 4 5; do
  echo "=== rodada $rodada $(date) ==="
  caffeinate -i .venv/bin/python scripts/01_exportar_anual.py "$@" && { echo "=== CONCLUÍDO $(date) ==="; exit 0; }
  sleep 300
done
echo "=== terminou com falhas após 5 rodadas $(date) ==="; exit 1
