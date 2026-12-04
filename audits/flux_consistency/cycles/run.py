"""Regenerate the flux consistency reports from the two published JSON files."""
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    with tempfile.TemporaryDirectory(prefix="icho3k-flux-audit-") as temp:
        env = dict(os.environ, ICHO3K_AUDIT_PARTS=temp, PYTHONDONTWRITEBYTECODE="1")

        def run(*args):
            subprocess.run([sys.executable, *args], cwd=HERE, env=env, check=True)

        directional = ["closed", "distributed", "open"]
        production = ["closed", "inorganic_oxic", "inorganic_anoxic", "carbon_free_oxic"]
        jobs = [("directions.py", mode) for mode in directional]
        jobs += [("production.py", mode) for mode in production]
        jobs += [("carriers.py",)]
        with ThreadPoolExecutor(max_workers=2) as pool:
            for result in [pool.submit(run, *job) for job in jobs]:
                result.result()
        run("directions.py", "combine")
        run("production.py", "combine")
        run("boundaries.py")
        run("witnesses.py")
        run("validate.py")


if __name__ == "__main__":
    main()
