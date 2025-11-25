# Dia 6 — Partículas quânticas em Poço 2D (completa)

Este repositório contém tudo para gerar e visualizar a densidade de probabilidade
|ψ(x,y,t)|² de uma superposição de modos de um poço infinito 2D.

## Conteúdo
- `calc_poco2d.c` : Código C que gera `density.bin` e (opcionalmente) `phase.bin`.
- `modes_example.txt` : Exemplo de lista de modos (n m real imag).
- `anim_poco2d.py` : Script Python que lê o binário e anima; pode exportar mp4.
- `build.sh`, `build.bat` : scripts de compilação.
- `README.md` : este arquivo.

## Requisitos
- C: gcc (ou clang)
- Python 3.8+ with:
  - numpy
  - matplotlib
- Optional: ffmpeg (para exportar MP4)
- Optional: sounddevice (para áudio procedural, pode ser integrado)

Instalar Python deps:
```bash
pip install numpy matplotlib

Como gerar dados (C)

Compilar:

# Linux / macOS
./build.sh

# Windows (cmd)
build.bat


Rodar (exemplo):

# usage: ./calc_poco2d [out_prefix] [Nx] [Ny] [frames] [dt] [modefile] [save_phase]
./calc_poco2d density 200 200 400 0.02 modes_example.txt 1
# will produce: density.bin and density_phase.bin


Se não quiser usar arquivo de modos, o programa usa um conjunto de 3 modos por padrão.

Visualizar (Python)
python anim_poco2d.py --in density.bin
# or export to mp4:
python anim_poco2d.py --in density.bin --out out.mp4

Notas

Ajuste parâmetros Nx, Ny, frames, dt para equilibrar resolução/tempo.

Para criar pacotes localizados, edite modes_example.txt (use modos próximos com fases apropriadas).

Para salvar a fase (útil para visualizações de fase/fluxo de probabilidade) passe save_phase=1 no comando C.

Gerar dados (exemplo, com modos do modes_example.txt e salvar phase):

./calc_poco2d density 300 300 500 0.02 modes_example.txt 1


Visualizar:

python anim_poco2d.py --in density.bin


Exportar MP4 (requer ffmpeg):

python anim_poco2d.py --in density.bin --out out.mp4