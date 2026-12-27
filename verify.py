"""Replay all numerical inequalities for the gas–solid transition."""
from pathlib import Path
import os
import subprocess
import sys

root = Path(__file__).resolve().parent / "verification"
steps = (
    "joining/verify.py",
    "surface/verify_spectrum.py",
    "surface/verify_pairs.py",
    "range/verify_spectrum.py",
    "range/verify_range.py",
)
for script in steps:
    print(f"\n--- {script} ---", flush=True)
    subprocess.run(
        [sys.executable, "-B", "-u", root / script],
        check=True,
        env=dict(os.environ, TMPDIR=str(root)),
    )
print("\nALL VERIFICATIONS PASSED")
