#!/usr/bin/env python3
"""Independent verification driver for PC-90406 (classical Lorenz attractor Hausdorff dimension).

Compiles and runs verify_lorenz.cpp with directed-rounding-safe flags, checks all
eight certification stages ([Check 0], [Check 1], [Check 1b], [Check 2]..[Check 6]),
and emits the JSON verdict line.
"""

import json
import os
import subprocess
import sys
import tempfile


def main() -> int:
    here = os.path.dirname(os.path.abspath(__file__))
    src = os.path.join(here, "verify_lorenz.cpp")
    hdr = os.path.join(here, "ni_boxes.h")
    if not os.path.isfile(src) or not os.path.isfile(hdr):
        print("ERROR: Missing verify_lorenz.cpp or ni_boxes.h", file=sys.stderr)
        return 1

    with tempfile.TemporaryDirectory(prefix="pc90406_verify_") as tmpdir:
        exe = os.path.join(tmpdir, "verify_lorenz")
        compile_cmd = [
            "g++",
            "-O2",
            "-fopenmp",
            "-frounding-math",
            "-fno-fast-math",
            "-fno-associative-math",
            "-std=c++17",
            "-I",
            here,
            src,
            "-o",
            exe,
        ]
        print("Compiling verify_lorenz.cpp with directed-rounding flags (-O2 -fopenmp -frounding-math -fno-fast-math -fno-associative-math -std=c++17)...", flush=True)
        comp = subprocess.run(compile_cmd, capture_output=True, text=True)
        if comp.returncode != 0:
            print("Compilation FAILED:", file=sys.stderr)
            print(comp.stderr, file=sys.stderr)
            return comp.returncode

        print("Running rigorous interval-arithmetic verifier...", flush=True)
        run = subprocess.run([exe], capture_output=True, text=True)
        print(run.stdout, end="", flush=True)
        if run.stderr:
            print(run.stderr, file=sys.stderr, end="", flush=True)
        if run.returncode != 0:
            return run.returncode

        # Validate required check lines and final JSON verdict
        required = ["[Check 0]", "[Check 1]", "[Check 1b]"] + [f"[Check {i}]" for i in range(2, 7)]
        for tag in required:
            if not any(tag in ln and "PASS" in ln for ln in run.stdout.splitlines()):
                print(f"ERROR: Missing passing {tag}", file=sys.stderr)
                return 1
        lines = [ln.strip() for ln in run.stdout.splitlines() if ln.strip()]
        verdict = json.loads(lines[-1])
        assert verdict.get("valid") is True
        assert verdict.get("L_rational") == "4113/2000"
        assert verdict.get("U_rational") == "60033/25000"
        return 0


if __name__ == "__main__":
    sys.exit(main())
