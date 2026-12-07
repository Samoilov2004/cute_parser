# cute_parser

Collect published cellular IC50 and CC50 measurements from a virus search or a DOI list.

## Run

```sh
cd ~/Desktop/cute_parser
python3 main.py
```

The launcher uses the project's `.venv` when present. On a new checkout, use Python 3.11 on Apple Silicon with macOS 26 or later for the pinned MLX version. From the project directory, set up the environment and download the local model once.

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/hf download mlx-community/Qwen3-8B-4bit \
  --revision 545dc4251c05440727734bcd94334791f6ab0192 \
  --local-dir models/qwen3-8b-4bit
```

## Architecture

По сути есть 2 режима, прокачка чисто списка doi или прокачка данных по id вируса, прокачивать можно либо просто базы данных, либо прям так