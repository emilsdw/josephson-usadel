"""Run the coursework notebook and export its selected plots."""

import argparse
import base64
from pathlib import Path

import nbformat
from nbclient import NotebookClient


def main():
    root = Path(__file__).resolve().parents[1]
    notebook = root / "notebooks" / "josephson_effect.ipynb"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-saved", action="store_true",
                        help="export the figures from the notebook's saved outputs")
    parser.add_argument("--output", type=Path, default=root / "figures")
    args = parser.parse_args()
    nb = nbformat.read(notebook, as_version=4)
    if not args.from_saved:
        NotebookClient(nb, timeout=None, kernel_name="python3").execute(cwd=str(notebook.parent))
    args.output.mkdir(parents=True, exist_ok=True)
    for cell in nb.cells:
        filename = cell.metadata.get("figure_file")
        if filename:
            image = next((o.get("data", {}).get("image/png") for o in cell.outputs
                          if "image/png" in o.get("data", {})), None)
            if image is None:
                raise RuntimeError(f"Missing notebook plot for {filename}")
            (args.output / filename).write_bytes(base64.b64decode(image))
            print(filename)


if __name__ == "__main__":
    main()
