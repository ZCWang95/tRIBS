"""Summarize full Big Spring outputs; confirm every expected serial and MPI timestamp."""
import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np


def outlet(prefix, hours):
    with Path(f"{prefix}_Outlet.qout").open() as stream:
        values = np.loadtxt(stream, delimiter=",", skiprows=1, ndmin=2)
    steps = hours * 16
    if values.shape != (steps, 3) or not np.isfinite(values).all():
        raise ValueError(f"Incomplete or nonfinite outlet file for {prefix}")
    if not np.array_equal(values[:, 0], np.arange(1, steps + 1) / 16):
        raise ValueError(f"Missing or shifted outlet timestamps for {prefix}")
    return values


def basin(prefix, hours, allow_extra_bin=False):
    with Path(f"{prefix}{hours:04d}_00.mrf").open() as stream:
        rows = list(csv.DictReader(stream))
    times = [float(row["Time_hr"]) for row in rows]
    # The baseline writes one additional bin. Compare the common model period.
    expected_times = list(range(1, hours + 1))
    if times != expected_times and not (allow_extra_bin and times == expected_times + [hours + 1]):
        raise ValueError(f"Incorrect MRF timeline for {prefix}")
    rows = rows[:hours]
    data = {key: np.array([float(row[key]) for row in rows]) for key in rows[0]}
    if not all(np.isfinite(v).all() for v in data.values()):
        raise ValueError(f"Nonfinite MRF values for {prefix}")
    with Path(f"{prefix}.{hours:04d}_00i").open() as stream:
        nodes = list(csv.DictReader(stream))
    area = sum(float(row["VAr"]) for row in nodes)
    porosity = sum(float(row["VAr"]) * float(row["ThetaS"]) for row in nodes) / area
    def change(values):
        return float(values[-1] - values[0])
    rain = float(data["MAP_mm_hr"].sum())
    et = float(data["MET_mm"].sum())
    snow_vapor_loss = -10 * sum(float(data[key].sum()) for key in
                                 ("AvSnSub_cm", "AvSnEvap_cm", "AvInSu_cm"))
    channel = float(data["Srf_m3_s"].sum()) * 3600 * 1000 / area
    storage = porosity * (change(data["MSMU_[]"] * data["MDGW_mm"]) - change(data["MDGW_mm"]))
    storage += 10 * (change(data["AvInSn_cm"]) + change(data["AvSWE_cm"]))
    residual = rain - et - snow_vapor_loss - channel - storage
    return data, dict(area_m2=area, rainfall_mm=rain, et_mm=et,
                      snow_vapor_loss_mm=snow_vapor_loss, outlet_depth_mrf_mm=channel,
                      approximate_storage_change_mm=storage,
                      approximate_mrf_balance_residual_mm_year=residual * 8766 / hours)


def solver(prefix):
    txt = Path(f"{prefix}.log").read_text(errors="replace")
    m = re.search(r"Channel routing solver: (\d+) reach solves, (\d+) not converged; net equation residual ([\d.eE+-]+)", txt)
    return None if m is None else dict(reach_solves=int(m[1]), unconverged=int(m[2]), net_residual_m3=float(m[3]))


def parity(a, b):
    diff = np.abs(a - b)
    return dict(differing=int(np.count_nonzero(diff)), max_absolute=float(diff.max()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("baseline", "candidate", "parallel"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--hours", type=int, default=35072)
    args = ap.parse_args()
    summary, series, mrf = {}, {}, {}
    for name in ("baseline", "candidate", "parallel"):
        prefix = getattr(args, name)
        values = outlet(prefix, args.hours)
        mrf[name], totals = basin(prefix, args.hours, allow_extra_bin=name == "baseline")
        q = values[:, 1]
        series[name] = values
        summary[name] = dict(rows=len(q), outlet_m3=float(q.sum() * 225),
                             peak_m3s=float(q.max()), peak_hour=float(values[q.argmax(), 0]),
                             **totals, solver=solver(prefix))
    a, b = series["candidate"], series["parallel"]
    summary["serial_mpi"] = dict(discharge=parity(a[:, 1], b[:, 1]), stage=parity(a[:, 2], b[:, 2]),
                                 mrf={k: parity(v, mrf["parallel"][k]) for k, v in mrf["candidate"].items()
                                      if not np.array_equal(v, mrf["parallel"][k])})
    print(json.dumps(summary, indent=2, allow_nan=False))
