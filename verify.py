"""Run both local suites from any working directory."""

import subprocess
import sys
from pathlib import Path


def main():
    root = Path(__file__).resolve().parent
    print("Python", sys.version.split()[0], flush=True)
    for name in ("check.py", "independent.py"):
        print(f"Running {name}", flush=True)
        subprocess.run([sys.executable, "-B", name], check=True, cwd=root)
    print("PASS (local checks only)")


if __name__ == "__main__":
    main()
