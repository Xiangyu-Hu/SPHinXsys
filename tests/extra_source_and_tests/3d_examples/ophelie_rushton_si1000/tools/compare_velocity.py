#!/usr/bin/env python3
"""Compare phase-averaged radial velocity to the Hall LDA reference."""
import argparse
import csv
import math
from pathlib import Path


RADII = (0.186, 0.224, 0.261)
PHASES = range(-29, 31)


def read_velocity(path):
    required = ("r_over_T", "phase_deg_rice", "Vr_over_Vtip")
    samples = {}
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        missing_columns = set(required) - set(reader.fieldnames or [])
        if missing_columns:
            raise ValueError(f"{path}: missing columns {sorted(missing_columns)}")
        for line, row in enumerate(reader, start=2):
            try:
                radius, phase, velocity = (float(row[name]) for name in required)
            except (TypeError, ValueError) as error:
                raise ValueError(f"{path}:{line}: invalid numeric input") from error
            if not all(map(math.isfinite, (radius, phase, velocity))):
                raise ValueError(f"{path}:{line}: nonfinite input")
            nearest_radius = min(RADII, key=lambda candidate: abs(candidate - radius))
            if abs(nearest_radius - radius) > 1e-8 or not phase.is_integer() or phase not in PHASES:
                raise ValueError(f"{path}:{line}: unexpected radius/phase ({radius}, {phase})")
            key = (nearest_radius, int(phase))
            if key in samples:
                raise ValueError(f"{path}:{line}: duplicate radius and phase {key}")
            samples[key] = velocity

    expected = {(radius, phase) for radius in RADII for phase in PHASES}
    missing = sorted(expected - samples.keys())
    if missing:
        raise ValueError(f"{path}: {len(missing)} missing samples, first keys {missing[:5]}")
    return samples


def assess(reference, simulation):
    points, summaries = [], []
    for radius in RADII:
        expected = [reference[radius, phase] for phase in PHASES]
        predicted = [simulation[radius, phase] for phase in PHASES]
        differences = [calc - exp for calc, exp in zip(predicted, expected)]
        if any(exp == 0 for exp in expected):
            raise ValueError(f"Reference at r/T={radius:.3f} contains zero; pointwise relative error undefined")
        point_errors = [100 * abs(delta / exp) for delta, exp in zip(differences, expected)]
        curve_error = 100 * math.hypot(*differences) / math.hypot(*expected)
        maximum_error = max(point_errors)
        exp_peak = expected.index(max(expected))
        sph_peak = predicted.index(max(predicted))

        points.extend(
            (radius, phase, exp, calc, delta, error)
            for phase, exp, calc, delta, error in zip(PHASES, expected, predicted, differences, point_errors)
        )
        summaries.append(
            (radius, len(expected), curve_error, maximum_error,
             maximum_error <= 10.0 + 1e-10, curve_error <= 10.0 + 1e-10,
             expected[exp_peak], PHASES[exp_peak], predicted[sph_peak], PHASES[sph_peak])
        )
    return points, summaries


def write_csv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("simulation", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    try:
        points, summaries = assess(read_velocity(args.reference), read_velocity(args.simulation))
        args.output_dir.mkdir(parents=True, exist_ok=True)
        write_csv(
            args.output_dir / "velocity_pointwise.csv",
            ("r_over_T", "phase_deg_rice", "exp_Vr_over_Vtip", "sph_Vr_over_Vtip",
             "signed_difference", "absolute_relative_error_pct"),
            points,
        )
        write_csv(
            args.output_dir / "velocity_summary.csv",
            ("r_over_T", "n_phase", "relative_L2_pct", "max_pointwise_error_pct",
             "all_points_le_10pct", "curve_L2_le_10pct",
             "exp_peak", "exp_peak_phase_deg", "sph_peak", "sph_peak_phase_deg"),
            summaries,
        )
    except (ValueError, OSError) as error:
        parser.exit(2, f"{error}\n")

    for radius, _, l2, worst, *_ in summaries:
        print(f"r/T={radius:.3f}: relative L2={l2:.3f}%, max pointwise={worst:.3f}%")
    print("Every radius curve meets 10%:", all(row[5] for row in summaries))
    print("Every phase point meets 10%:", all(row[4] for row in summaries))


if __name__ == "__main__":
    main()
