"""Build the data, figures, report and self-contained interactive explorer."""
import argparse
from pathlib import Path
from src import experiment, figures, explorer, report


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, default=Path(__file__).resolve().parent,
                     help="destination folder for this fixed experiment")
    cli.add_argument("--from-csv", action="store_true",
                     help="rebuild the visuals from the reference CSVs in the output folder")
    args = cli.parse_args()
    out = args.output.resolve()
    results = out / "results"
    data = experiment.read(results) if args.from_csv else experiment.run(results)
    figures.build(data, results)
    explorer.build(data, out / "Entanglement_Explorer.html")
    report.build(data, results, out / "Entanglement_Dynamics.pdf")
    print(f"Results, explorer and report are in {out}")


if __name__ == "__main__":
    main()
