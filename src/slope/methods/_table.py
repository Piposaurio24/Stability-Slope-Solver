"""A slice-by-slice table, laid out like a hand calculation, shared by the methods."""

from __future__ import annotations

import numpy as np

Column = tuple[str, str, int, int, np.ndarray]  # heading, unit, width, decimals, one value per slice


def format_table(columns: list[Column], sums: dict[str, float], result: str) -> str:
    """The columns slice by slice, a row of sums under the columns named in sums, then the result line."""
    n = len(columns[0][4])
    total = ["sum".rjust(columns[0][2])]
    for head, _, w, d, _ in columns[1:]:
        total.append(f"{sums[head]:>{w}.{d}f}" if head in sums else " " * w)
    lines = [
        " ".join(f"{head:>{w}}" for head, _, w, _, _ in columns),
        " ".join(f"{unit:>{w}}" for _, unit, w, _, _ in columns),
        *(" ".join(f"{v[i]:>{w}.{d}f}" for _, _, w, d, v in columns) for i in range(n)),
        " ".join(total).rstrip(),
        result,
    ]
    return "\n".join(lines)
