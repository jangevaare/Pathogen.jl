"""Build the seven teaching notebooks from plain Julia files. No kernel is needed."""
from pathlib import Path
import argparse
import json

root = Path(__file__).resolve().parent
lessons = ("sis", "progression", "attribution", "sir", "phylo", "hagelloch", "tomato")


def notebook(lesson):
    source = (root / "lessons" / f"{lesson}.jl").read_text(encoding="utf-8")
    cells = []
    for section in source.split("# %% ")[1:]:
        heading, text = section.split("\n", 1)
        kind, _, description = heading.partition(" | ")
        lines = text.strip().splitlines(keepends=True)
        if kind == "markdown":
            lines = [line.removeprefix("# ").removeprefix("#\n") if line != "#\n" else "\n"
                     for line in lines]
        cell = dict(cell_type=kind, id=f"{lesson}-{len(cells)+1}", source=lines, metadata={})
        if kind == "code":
            cell.update(execution_count=None, outputs=[])
            if description:
                cell["metadata"]["pathogen_alt"] = description
        cells.append(cell)
    kernel = dict(name="pathogen", language="julia", display_name="Pathogen")
    return dict(cells=cells, metadata=dict(kernelspec=kernel), nbformat=4, nbformat_minor=5)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Fail on stale source or saved output")
    options = parser.parse_args()
    for lesson in lessons:
        target = root / "examples" / lesson / f"{lesson}.ipynb"
        expected = json.dumps(notebook(lesson), indent=1, ensure_ascii=False) + "\n"
        if options.check:
            if target.read_text(encoding="utf-8") != expected:
                raise SystemExit(f"Regenerate {target.name} with python docs/notebooks.py")
        else:
            target.write_text(expected, encoding="utf-8")
