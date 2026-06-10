#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.io import loadmat


def load_qn(path: Path) -> np.ndarray:
    data = loadmat(path)
    if "qn" not in data:
        raise KeyError(f"{path} does not contain variable qn")
    return np.asarray(data["qn"], dtype=np.float64).reshape(-1)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cpp-dir", required=True, type=Path)
    parser.add_argument("--matlab-dir", required=True, type=Path)
    parser.add_argument("--nt", required=True, type=int)
    parser.add_argument("--dt", required=True, type=float)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for step in range(args.nt + 1):
        filename = f"qn_step_{step:06d}.mat"
        cpp_q = load_qn(args.cpp_dir / filename)
        matlab_q = load_qn(args.matlab_dir / filename)
        if cpp_q.shape != matlab_q.shape:
            raise ValueError(
                f"shape mismatch at step {step}: C++ {cpp_q.shape}, MATLAB {matlab_q.shape}"
            )

        diff = cpp_q - matlab_q
        abs_l2 = float(np.linalg.norm(diff))
        matlab_l2 = float(np.linalg.norm(matlab_q))
        rows.append(
            {
                "step": step,
                "time": step * args.dt,
                "abs_l2": abs_l2,
                "rel_l2": abs_l2 / max(1.0, matlab_l2),
                "abs_linf": float(np.max(np.abs(diff))) if diff.size else 0.0,
                "rms": float(np.sqrt(np.mean(diff * diff))) if diff.size else 0.0,
            }
        )

    with args.out.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=["step", "time", "abs_l2", "rel_l2", "abs_linf", "rms"]
        )
        writer.writeheader()
        writer.writerows(rows)

    max_linf = max(rows, key=lambda row: row["abs_linf"])
    max_rel = max(rows, key=lambda row: row["rel_l2"])
    final = rows[-1]
    print(f"wrote {args.out}")
    print(
        "max abs_linf: step={step}, time={time:.17g}, abs_linf={abs_linf:.17e}, "
        "rel_l2={rel_l2:.17e}".format(**max_linf)
    )
    print(
        "max rel_l2: step={step}, time={time:.17g}, rel_l2={rel_l2:.17e}, "
        "abs_linf={abs_linf:.17e}".format(**max_rel)
    )
    print(
        "final: step={step}, time={time:.17g}, abs_l2={abs_l2:.17e}, "
        "rel_l2={rel_l2:.17e}, abs_linf={abs_linf:.17e}, rms={rms:.17e}".format(
            **final
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
