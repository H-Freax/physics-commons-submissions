#!/usr/bin/env python3
"""
Standalone verifier wrapper for Physics Commons PC-90415 (all 9 observables).

Compiles verify_pc90415.cpp in a temporary directory using strict IEEE-754
outward-rounding flags (zero external libraries, -Wall -Wextra -Werror),
executes the C++17 interval-arithmetic proof checker, validates every check
and observable enclosure, and emits a machine-readable JSON verdict on the
final line.

Usage:
    python3 -I verify.py              # Verify all 9 observables (default)
    python3 -I verify.py --obs 0      # Spot-check a single observable (0..8)
"""

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import time


OBS_NAMES = [
    "z^4",
    "y^2",
    "y^2*z",
    "x^4",
    "x^2*y^2",
    "x^2*z^2",
    "x*y^3",
    "y^4",
    "y^2*z^2",
]


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Rigorous interval-arithmetic verifier for PC-90415."
    )
    parser.add_argument(
        "--obs",
        type=int,
        default=None,
        choices=range(len(OBS_NAMES)),
        help="Verify only a single observable index (0..8).",
    )
    parser.add_argument(
        "--from",
        dest="from_obs",
        type=int,
        default=0,
        choices=range(len(OBS_NAMES)),
        help="Start verification from observable index (0..8).",
    )
    args = parser.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    cpp_src = os.path.join(here, "verify_pc90415.cpp")
    hdr_src = os.path.join(here, "pc90415_certs.h")
    if not os.path.isfile(cpp_src) or not os.path.isfile(hdr_src):
        print("FATAL: missing verify_pc90415.cpp or pc90415_certs.h", file=sys.stderr)
        return 1

    t0 = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="pc90415_build_") as build_dir:
        bin_path = os.path.join(build_dir, "verify_pc90415")
        compile_cmd = [
            "g++",
            "-O2",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-fopenmp",
            "-frounding-math",
            "-fno-fast-math",
            "-fno-associative-math",
            "-std=c++17",
            "-I",
            here,
            cpp_src,
            "-o",
            bin_path,
        ]
        print("[verify.py] Compiling C++17 interval verifier...", flush=True)
        comp = subprocess.run(compile_cmd, capture_output=True, text=True)
        if comp.returncode != 0:
            print("[verify.py] Compilation FAILED:", file=sys.stderr)
            if comp.stdout:
                print(comp.stdout, file=sys.stderr)
            if comp.stderr:
                print(comp.stderr, file=sys.stderr)
            return 1
        print("[verify.py] Compilation succeeded (-Wall -Wextra -Werror, 0 warnings).", flush=True)

        run_cmd = [bin_path]
        if args.obs is not None:
            run_cmd.extend(["--obs", str(args.obs)])
            expected_indices = [args.obs]
        else:
            if args.from_obs > 0:
                run_cmd.extend(["--from", str(args.from_obs)])
            expected_indices = list(range(args.from_obs, len(OBS_NAMES)))

        proc = subprocess.Popen(
            run_cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,
        )
        captured_lines = []
        assert proc.stdout is not None
        for line in proc.stdout:
            sys.stdout.write(line)
            sys.stdout.flush()
            captured_lines.append(line.rstrip("\n"))
        rc = proc.wait()

    wall_sec = round(time.monotonic() - t0, 2)
    full_text = "\n".join(captured_lines)

    required_shared = [
        "[Check 0] IEEE-754 FE_UPWARD interval arithmetic & trig self-test: PASS",
        "[Check 1] Rigorous Krawczyk proof of O = LR: PASS",
        "[Check 2] Global tubular diffeomorphism Psi on S^1 x B_{0.070}: PASS",
        "[Check 3a] Floquet M-matrix dichotomy on [0, pi] (65536 subintervals): PASS",
    ]
    shared_ok = all(marker in full_text for marker in required_shared)

    settled = {}
    obs_re = re.compile(
        r"^\[Obs (\d+): (\S+)\s*\] PROVED EXACT OPTIMALITY & UNIQUENESS \(([0-9.]+)s\)$"
    )
    avg_re = re.compile(r"^\s*<Phi>_O in \[([0-9.\-]+), ([0-9.\-]+)\]$")

    for i, line in enumerate(captured_lines):
        m = obs_re.match(line)
        if m:
            idx = int(m.group(1)) - 1
            name = m.group(2)
            sec = float(m.group(3))
            lo_str, hi_str = None, None
            if i + 1 < len(captured_lines):
                m2 = avg_re.match(captured_lines[i + 1])
                if m2:
                    lo_str, hi_str = m2.group(1), m2.group(2)
            settled[name] = {
                "index": idx,
                "enclosure": [lo_str, hi_str],
                "seconds": sec,
            }

    expected_names = [OBS_NAMES[i] for i in expected_indices]
    all_expected_ok = all(
        name in settled and settled[name]["enclosure"][0] is not None
        for name in expected_names
    )
    valid = (rc == 0) and shared_ok and all_expected_ok

    verdict = {
        "valid": valid,
        "problem": "PC-90415",
        "settled_count": len(settled),
        "expected_count": len(expected_names),
        "total_observables": len(OBS_NAMES),
        "full_problem_settled": valid and (len(settled) == len(OBS_NAMES)),
        "observables": settled,
        "wall_seconds": wall_sec,
    }
    print(json.dumps(verdict), flush=True)
    return 0 if valid else 1


if __name__ == "__main__":
    sys.exit(main())
