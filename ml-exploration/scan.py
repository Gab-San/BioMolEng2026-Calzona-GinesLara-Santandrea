"""Run a resumable FoldX PositionScan on each built parent structure."""
from concurrent.futures import ThreadPoolExecutor
from math import isfinite
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PIPE = HERE.parent / "pipeline"
OUTPUT = PIPE / "output"
SCAN = OUTPUT / "position_scan"
CODES = dict(line.split() for line in (PIPE / "amino_acid_codes.txt").read_text().splitlines())


def residues(pdb):
    for line in pdb.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            yield CODES[line[17:20]] + line[21] + line[22:26].strip()


def result_path(parent, site):
    directory = SCAN if parent == "WT" else SCAN / "parents" / parent
    return directory / (site[2:] + ".txt")


def substitutions(path, site):
    values = {}
    for line in path.read_text().splitlines():
        code, energy = line.split()
        original = CODES[code[:3]] + code[3:-1]
        target = {"e": "H", "o": "H", "f": "H"}.get(code[-1], code[-1])
        if original != site or target not in CODES.values() or not isfinite(float(energy)):
            raise ValueError(f"Unexpected FoldX result in {path}: {line}")
        if target != site[0]:
            values[target] = float(energy)
    if len(values) != 19:
        raise ValueError(f"Incomplete position scan in {path}")
    return values


def scan(job):
    pdb, site = job
    path = result_path(pdb.parent.name, site)
    if path.exists():
        substitutions(path, site)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent) as tmp:
        subprocess.run(["foldx", "--command=PositionScan", f"--pdb={pdb.name}",
                        f"--pdb-dir={pdb.parent}/", f"--positions={site}a"],
                       cwd=tmp, stdout=subprocess.DEVNULL, check=True)
        result = Path(tmp) / f"PS_{pdb.stem}_scanning_output.txt"
        substitutions(result, site)
        result.replace(path)


if __name__ == "__main__":
    parents = sorted((OUTPUT / "build_model").glob("*/1COF_Repair_1.pdb"))
    jobs = [(pdb, site) for pdb in parents for site in residues(pdb)]
    with ThreadPoolExecutor(max_workers=12) as pool:
        for i, _ in enumerate(pool.map(scan, jobs), 1):
            if i % 135 == 0:
                print(f"{i}/{len(jobs)} positions checked", flush=True)
