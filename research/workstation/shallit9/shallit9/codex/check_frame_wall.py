#!/usr/bin/env python3
"""Compare the C wall to tools/wall.py on the full requested small rectangle."""
from hashlib import sha256
from pathlib import Path
from subprocess import run
import sys
from time import perf_counter

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from wall import wall_mod  # noqa: E402


def main():
    binary = HERE / "frame_wall"
    nmax, kmax = 60, 400
    for p in (2, 3, 5, 7):
        start = perf_counter()
        completed = run([binary, str(p), str(nmax), str(kmax)], capture_output=True, check=True)
        print(completed.stderr.decode().strip(), flush=True)
        actual = completed.stdout
        expected, fallbacks = wall_mod(p, nmax, kmax)
        expected_bytes = b"".join(map(bytes, expected))
        if len(actual) != len(expected_bytes):
            raise RuntimeError(f"p={p}: lengths {len(actual)} != {len(expected_bytes)}")
        if actual != expected_bytes:
            for i, (value, reference) in enumerate(zip(actual, expected_bytes)):
                if value != reference:
                    n, k = divmod(i, kmax + 1)
                    raise RuntimeError(f"p={p}, n={n}, k={k}: C={value}, wall.py={reference}")
        print(f"p={p} MATCH cells={len(actual)} zeros={actual.count(0)} "
              f"reference_fallbacks={fallbacks} sha256={sha256(actual).hexdigest()} "
              f"elapsed_s={perf_counter() - start:.3f}", flush=True)


if __name__ == "__main__":
    main()
