"""Write result tables as CSV next to the figures."""
import csv
from pathlib import Path

RESULTS_DIR = Path("cho_results")


def write_csv(header, rows, name, folder=RESULTS_DIR):
    """Write one table and return its path. The folder is created if needed."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / (name + ".csv")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)
    return path
