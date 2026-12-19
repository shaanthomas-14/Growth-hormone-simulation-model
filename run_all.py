"""
run_all.py
==========

Runs the whole project end to end: the tests first, then every stage in
order, regenerating all the figures.

    python3 run_all.py              everything (about 4 minutes)
    python3 run_all.py --quick      tests and Stages 1-3 only
    python3 run_all.py --tests      just the tests

The tests run FIRST and the run stops if any of them fail, so a broken
model never silently produces a set of plausible-looking figures.
"""

import subprocess
import sys
import time

STAGES = [
    ("test_model.py", "Tests", "every correctness check"),
    ("stage1_run.py", "Stage 1", "GH dosing and the IGF-1 feedback loop"),
    ("stage2_run.py", "Stage 2", "growth speed and growth-plate closure"),
    ("stage3_run.py", "Stage 3", "the dose sweep and the negative result"),
    ("stage4_run.py", "Stage 4", "growing weight, with the dose following"),
    ("stage6_run.py", "Stage 6", "the model sweet spot, and which rule fired"),
    ("stage7_fit.py", "Stage 7", "fitting the growth half to real CDC data"),
    ("sensitivity.py", "Sensitivity",
     "how much the answer rests on the ASSUMED harm threshold"),
]


def main():
    args = sys.argv[1:]
    todo = STAGES
    if "--tests" in args:
        todo = STAGES[:1]
    elif "--quick" in args:
        todo = STAGES[:4]

    started = time.time()
    for script, label, blurb in todo:
        print()
        print("#" * 72)
        print(f"# {label}: {blurb}")
        print(f"# ({script})")
        print("#" * 72)
        t0 = time.time()
        result = subprocess.run([sys.executable, script])
        print(f"\n[{label} finished in {time.time() - t0:.1f}s]")
        if result.returncode != 0:
            print(f"\n{label} FAILED (exit {result.returncode}). Stopping here.")
            return result.returncode

    print()
    print("=" * 72)
    print(f"Everything finished in {time.time() - started:.1f}s. "
          f"Figures are in figures/.")
    print("=" * 72)
    return 0


if __name__ == "__main__":
    sys.exit(main())
