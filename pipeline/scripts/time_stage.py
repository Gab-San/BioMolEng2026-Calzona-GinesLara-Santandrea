"""Measure a pipeline stage and append its results to a run report."""
from pathlib import Path
import subprocess
import sys
from time import monotonic


def main():
    report_path, stage, *command = sys.argv[1:]
    with Path(report_path).open("a", encoding="utf-8") as report:
        started = monotonic()
        result = subprocess.run(command, check=False)
        elapsed = monotonic() - started
        print(f"\n{stage}\n{'-' * len(stage)}", file=report)
        print(f"Elapsed time   {elapsed:.2f} s  ({elapsed / 60:.2f} min)", file=report)
    return result.returncode if result.returncode >= 0 else 128 - result.returncode


if __name__ == "__main__":
    sys.exit(main())
