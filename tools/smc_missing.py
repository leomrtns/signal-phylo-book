"""Reproduce the missing-tip comparison with a built phyloSMC executable.

Run python3 tools/smc_missing.py /path/to/phyloSMC > missing-tip.tsv
The TSV goes to stdout. A summary goes to stderr.
"""
import csv
from math import exp, sqrt
from pathlib import Path
import re
from statistics import mean, stdev
import subprocess
import sys
from tempfile import TemporaryDirectory


def compare(executable, alignment):
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["route", "moves", "seed", "log_evidence", "ess",
                     "stages", "accepted", "proposals", "ancestors"])
    truth = (1-(15/17)**2)/16
    print("Exact evidence", truth, file=sys.stderr)
    for route, moves in [("direct", 0), ("online", 0), ("online", 2)]:
        estimates, ancestors, equal = [], [], 0
        cmd = [executable, str(alignment), "--model", "jc69", "--parameters",
               "fixed", "--branch-rate", "10", "--particles", "512",
               "--moves", str(moves), "--workers", "1"]
        if route == "online":
            cmd += ["--initial-taxa", "2"]
        for seed in range(1, 129):
            run = subprocess.run(cmd + ["--seed", str(seed)], check=True,
                                 stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                                 text=True)
            m = re.search(r"log evidence (\S+); ESS (\S+)/512; stages (\d+); "
                          r"accepted (\d+)/(\d+); initial ancestors (\d+)", run.stderr)
            if not m:
                raise ValueError(run.stderr)
            writer.writerow([route, moves, seed, *m.groups()])
            estimates.append(exp(float(m[1])))
            ancestors.append(int(m[6]))
            equal += float(m[2]) == 512
        print(route, moves, "mean", mean(estimates), "SD", stdev(estimates),
              "RMSE", sqrt(mean((v-truth)**2 for v in estimates)),
              "mean ancestors", mean(ancestors), "ESS printed as 512", equal,
              file=sys.stderr)


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        path = Path(directory) / "three.fa"
        path.write_text(">A\nA\n>B\nC\n>C\nN\n")
        compare(sys.argv[1], path)
