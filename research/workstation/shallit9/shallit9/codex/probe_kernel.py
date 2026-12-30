#!/usr/bin/env python3
"""Compute the inclusive wall and probe exact finite samples of its 2-kernel."""
from hashlib import sha256
from pathlib import Path
from subprocess import run
import sys
from time import perf_counter

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from seq import prefix  # noqa: E402

NMAX, KMAX, EMAX = 512, 4096, 8
PRIMES = (2, 3, 5, 7)


def compute_wall(p, multiplier):
    result = run([HERE / "frame_wall", str(p), str(NMAX), str(KMAX), str(multiplier)],
                 capture_output=True, check=True)
    print(result.stderr.decode().strip(), flush=True)
    return result.stdout


def direct_det(a, n, k, p):
    """Independent finite-field Gaussian elimination on one Hankel matrix."""
    indices = np.arange(n)
    matrix = a[k + indices[:, None] + indices[None, :]].copy()
    determinant = 1
    for col in range(n):
        candidates = np.flatnonzero(matrix[col:, col])
        if not candidates.size:
            return 0
        pivot_row = col + int(candidates[0])
        if pivot_row != col:
            matrix[[col, pivot_row], col:] = matrix[[pivot_row, col], col:]
            determinant = -determinant
        pivot = int(matrix[col, col])
        determinant = determinant * pivot % p
        tail = matrix[col + 1:, col:]
        factors = tail[:, 0] * pow(pivot, -1, p) % p
        tail[:] = (tail - factors[:, None] * matrix[col, col:]) % p
    return determinant


def probe(wall):
    # 512x4096 means that every residue class has the same shape at a
    # given level. Use a fixed 2x16 prefix to compare across all levels.
    dyadic = wall[:NMAX, :KMAX]
    height, width = NMAX >> EMAX, KMAX >> EMAX
    seen = set()
    print("e candidates full_shape full_distinct common_2x16 cumulative_2x16 common_2x8", flush=True)
    for e in range(EMAX + 1):
        stride = 1 << e
        full, common, half = set(), set(), set()
        for r in range(stride):
            for s in range(stride):
                sample = dyadic[r::stride, s::stride]
                full.add(sample.tobytes())
                common.add(sample[:height, :width].tobytes())
                half.add(sample[:height, :width // 2].tobytes())
        seen.update(common)
        print(f"{e:1d} {stride**2:10d} {NMAX//stride}x{KMAX//stride} {len(full):13d} "
              f"{len(common):11d} {len(seen):15d} {len(half):10d}", flush=True)


def main():
    points = ((61, 400), (64, 4096), (127, 0), (128, 1024), (256, 4096),
              (257, 1357), (384, 1701), (509, 1), (511, 4095), (512, 0),
              (512, 2048), (512, 4096))
    a = np.array(prefix(KMAX + 2 * NMAX - 1), dtype=np.int16)
    for p in PRIMES:
        start = perf_counter()
        data = compute_wall(p, 1)
        expected_size = (NMAX + 1) * (KMAX + 1)
        if len(data) != expected_size:
            raise RuntimeError(f"p={p}: expected {expected_size} bytes, got {len(data)}")
        if data != compute_wall(p, 2):
            raise RuntimeError(f"p={p}: wall changed when doubling the period")
        wall = np.frombuffer(data, dtype=np.uint8).reshape(NMAX + 1, KMAX + 1)
        if np.any(wall >= p) or np.any(wall[0] != 1):
            raise RuntimeError(f"p={p}: invalid residues or order-zero row")
        orig = a % p
        direct = []
        for n, k in points:
            expected = direct_det(orig, n, k, p)
            if wall[n, k] != expected:
                raise RuntimeError(f"p={p}, n={n}, k={k}: C={wall[n, k]}, direct={expected}")
            direct.append(expected)
        artifact = HERE / f"wall_p{p}_n512_k4096.u8"
        artifact.write_bytes(data)
        if artifact.read_bytes() != data:
            raise RuntimeError(f"{artifact}: saved bytes differ")
        print(f"p={p} MATCH doubled_period_cells={len(data)} direct_det_cells={len(direct)} "
              f"zeros={data.count(0)} sha256={sha256(data).hexdigest()}", flush=True)
        print(f"p={p} direct (n,k,H_mod_p): {list(zip((n for n, k in points), (k for n, k in points), direct))}",
              flush=True)
        probe(wall)
        print(f"p={p} elapsed_s={perf_counter() - start:.3f}", flush=True)


if __name__ == "__main__":
    main()
