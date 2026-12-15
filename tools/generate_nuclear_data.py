#!/usr/bin/env python3
"""Print a C++ NuclearData array from the fixed-width AME2026 mass table."""

import argparse
from decimal import Decimal
from pathlib import Path


def read_nuclides(path):
    rows = []
    in_table = False
    with path.open() as source:
        for line in source:
            if line.startswith("1N-Z"):
                in_table = True
                next(source)  # Units line.
                continue
            if not in_table or not line.strip():
                continue
            try:
                # Fixed columns from the Fortran format in mass.mas26.
                n = int(line[4:9])
                z = int(line[9:14])
                a = int(line[14:19])
                symbol = line[20:23].strip()
                # '#' replaces the decimal point for estimated masses.
                mass = Decimal(line[96:99]) + Decimal(
                    line[100:113].strip().replace("#", ".")
                ) / Decimal(1000000)
                if a != n + z or not symbol.isalpha() or not mass.is_finite():
                    raise ValueError("invalid nuclide")
            except (ValueError, ArithmeticError) as exc:
                raise ValueError(f"{path}: invalid mass row: {line.rstrip()}") from exc
            rows.append((z, a, mass, symbol))
    if not rows:
        raise ValueError(f"{path}: no nuclides found")
    # For a fixed Z, increasing A is equivalent to increasing N.
    return sorted(rows, key=lambda row: (row[0], row[1] - row[0]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input", type=Path,
        help="mass table in AME2026 fixed-width format (e.g. data/mass.mas26)",
    )
    args = parser.parse_args()
    try:
        rows = read_nuclides(args.input)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print("const NuclearData nuclear_data[] = {")
    for z, a, mass, symbol in rows:
        print(f'\t{{{z}, {a}, {mass:.11f}, "{symbol}"}},')
    print("};")


if __name__ == "__main__":
    main()
