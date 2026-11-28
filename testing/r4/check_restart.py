"""Compare the complete resumed outlet record against the continuous simulation."""
import argparse
import csv
import math
from decimal import Decimal


def read_outlet(path, duration, step_minutes):
    count = int(duration * 60 / step_minutes)
    if count * step_minutes != duration * 60:
        raise ValueError("Duration must be a multiple of the model step")
    with open(path) as src:
        rows = list(csv.DictReader(src))
    if len(rows) != count:
        raise ValueError(f"{path}: expected {count} samples, found {len(rows)}")
    values = []
    for i, row in enumerate(rows, 1):
        # The outlet writer rounds time to four decimal places.
        if abs(Decimal(row["Time_hr"]) - i * step_minutes / 60) > Decimal("0.00005"):
            raise ValueError(f"{path}: unexpected timestamp in row {i}")
        sample = (float(row["Qstrm_m3_s"]), float(row["Hlev_m"]))
        if not all(math.isfinite(value) for value in sample):
            raise ValueError(f"{path}: non-finite outlet value in row {i}")
        values.append(sample)
    return values


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("continuous")
    parser.add_argument("resumed")
    parser.add_argument("--split-hours", type=Decimal, required=True)
    parser.add_argument("--duration-hours", type=Decimal, required=True)
    parser.add_argument("--step-minutes", type=Decimal, required=True)
    args = parser.parse_args()
    if args.step_minutes <= 0 or not 0 < args.split_hours < args.duration_hours or args.split_hours * 60 % args.step_minutes:
        parser.error("Split must be an interior step boundary")
    reference = read_outlet(args.continuous, args.duration_hours, args.step_minutes)
    resumed = read_outlet(args.resumed, args.duration_hours - args.split_hours, args.step_minutes)
    differences = sum(a != b for a, b in zip(reference[int(args.split_hours * 60 / args.step_minutes):], resumed))
    if differences:
        raise SystemExit(f"FAIL: {differences} resumed outlet samples differ")
    print(f"PASS: all {len(resumed)} resumed discharge and stage samples match")
