"""Lid-driven cavity vs Ghia, Ghia & Shin (1982), Table I. Usage: check_cavity.py <cavity executable>"""
import csv, pathlib, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parents[1]
COLUMN = {100: 1, 400: 2, 1000: 3}
LIMIT = {100: 0.01, 400: 0.01, 1000: 0.02}   # max |u - u_Ghia| in lid-speed units, 128x128


def ghia(re):
    rows = [l.split() for l in (ROOT / "data/ghia1982/u_centerline.txt").read_text().splitlines()
            if l.strip() and not l.startswith("#")]
    return [(float(r[0]), float(r[COLUMN[re]])) for r in rows]


def run(exe, re, n, out):
    code = subprocess.run([exe, str(re), str(n), str(out)], check=False).returncode
    with open(out) as f:
        table = {round(float(r["y"]), 4): float(r["u"]) for r in csv.DictReader(f)}
    return code == 0, [(y, u, table[round(y, 4)]) for y, u in ghia(re)]


if __name__ == "__main__":
    exe = str(pathlib.Path(sys.argv[1]).resolve())
    ok = True
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(3) as pool:
        jobs = {re: pool.submit(run, exe, re, 128, pathlib.Path(tmp) / f"{re}.csv") for re in COLUMN}
        for re, job in jobs.items():
            conv, rows = job.result()
            err = max(abs(a - b) for _, a, b in rows)
            good = conv and err < LIMIT[re]
            ok &= good
            print(f"Re {re:5d}: max error {err:.4f} (limit {LIMIT[re]})  {'PASS' if good else 'FAIL'}")
    sys.exit(0 if ok else 1)
