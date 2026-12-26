"""Run the exact checks from the directory containing this file. No network."""
from pathlib import Path
import subprocess, sys, os
import flint

batches = {
    "pairs": ["pair_test", "pair_bound 200"],
    "bounds": ["GridBound 10000", "exact_upper 300", "rows_nbound 100", "rows_beta 150", "u2_sieve"],
    "lower": ["rows_check", "exact_branch", "central_check", "central_extra", "near_range",
              "near_full", "b2_verify", "b2_cover", "b4_check"],
    "middle": ["factors_check", "factors_cert", "min_cell", "n2_effective",
               "b3_small_check", "n2_ceff", "b3_large_check"],
    "upper": ["high_height", "u2_cert", "u2_j310", "u2_eff", "u2_middle", "u2_outer", "n3_final"]
}
def run(batch):
    for job in batches[batch]:
        name,*args = job.split()
        cmd = [sys.executable, "-B", name+".py", *args]
        if name == "GridBound":
            cmd = ["java", "-Xmx192m", "-XX:ActiveProcessorCount=1", "GridBound.java", *args]
        print(">>>", job, flush=True)
        result = subprocess.run(cmd, stdout=subprocess.PIPE, encoding="utf-8", check=True)
        print(result.stdout.rstrip(), flush=True)
        if name=="GridBound": assert "no solution in either strict branch through g=10000" in result.stdout
        if name=="pair_bound": assert "integer roots 0 no solution" in result.stdout
        if name=="exact_upper": assert "18128, 0, 0, 0, 0" in result.stdout
    print("Completed",batch, flush=True)

if __name__=="__main__":
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Enable assertions. Do not use -O or PYTHONOPTIMIZE.")
    os.chdir(Path(__file__).resolve().parent)
    os.environ["PYTHONUTF8"]="1"
    print("Python",sys.version,"python-flint",flint.__version__, flush=True)
    for group in sys.argv[1:] or batches: run(group)

