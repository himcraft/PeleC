#!/usr/bin/env python3
"""End-to-end tests for the 2D MPI CPU PeleC-Sod and optional TGReact builds."""

import argparse
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "Tools"))
from read_tracers import history, records  # noqa: E402


def run(directory, executable, inputs, ranks, *args):
    command = ["mpiexec", "-n", str(ranks), str(executable), inputs, *args]
    result = subprocess.run(command, cwd=directory, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, timeout=180)
    if result.returncode:
        raise RuntimeError(f"{command} failed\n{result.stdout[-3000:]}")


def read(directory, number=None):
    columns, segments = history(directory / "tracers", number)
    data = {}
    last = -1
    for row in records(columns, segments):
        key = row[0], row[4], row[5]  # sample, batch, seed
        assert key not in data, f"duplicate {key}"
        assert row[0] >= last
        assert all(map(math.isfinite, row)) and min(row[13:16]) > 0
        last = row[0]
        data[key] = row
    return data


def shock_and_restart(directory, sod):
    run(directory, sod, "tracers.inp", 2)
    data = read(directory)
    expected = {(i, b, s) for i in range(21)
                for b in range(i // 5 + 1) for s in range(24)}
    assert data.keys() == expected
    assert {row[7] for row in data.values()} == {0, 1, 2}
    assert data[0, 0, 8][15] < 0.11 and data[20, 0, 8][15] > 0.25
    assert all(abs(row[1] - i * .005) < 1.e-14 and
               abs(row[6] - b * .025) < 1.e-14 and
               row[2:4] == data[5 * b, b, s][2:4]
               for (i, b, s), row in data.items())
    # Roll back even though the first execution has a complete later history.
    run(directory, sod, "tracers.inp", 1, "amr.restart=chk00010",
        "amr.checkpoint_files_output=0")
    resumed = read(directory)
    assert resumed.keys() == data.keys()
    assert data == read(directory, 0)
    for key, row in resumed.items():
        assert all(math.isclose(x, y, rel_tol=1.e-11, abs_tol=1.e-14)
                   for x, y in zip(row, data[key])), key
    assert len(list(records(*history(directory / "tracers"), batch=0, seed=8))) == 21
    output = subprocess.check_output(
        [sys.executable, str(ROOT / "Tools/read_tracers.py"), "tracers",
         "--batch", "0", "--seed", "8", "--frame-speed", "-2"],
        cwd=directory, text=True)
    rows = list(csv.DictReader(output.splitlines()))
    assert len(rows) == 21
    assert math.isclose(float(rows[-1]["x_lab"]), data[20, 0, 8][9] - 0.2)
    assert math.isclose(float(rows[-1]["u_lab"]), data[20, 0, 8][11] - 2)
    print(f"Sod shock, rollback and 2-to-1 MPI restart: {len(data)} records OK")


def passive(directory, sod):
    for state in (0, 1):
        run(directory, sod, "tracers.inp", 2, f"tracer.enabled={state}",
            "amr.checkpoint_files_output=0", "amr.plot_files_output=1",
            f"amr.plot_file=plt{state}_", "pelec.fixed_dt=0.005",
            "pelec.init_shrink=1.0")
    base = directory / "plt0_00020"
    other = directory / "plt1_00020"
    files = list(base.glob("Level_*/Cell_*"))
    assert files
    for path in files:
        assert path.read_bytes() == (other / path.relative_to(base)).read_bytes(), path
    print("Aligned fixed steps: flow data identical with tracers on/off")


def aligned_clock(directory, sod):
    # The accumulated 10 ns clock drifts relative to sample*interval. A
    # spurious half-step or early deletion loses the final 18.04 us row.
    for stride in (1, 2):
        run(directory, sod, "sod-1.inp", 1, "amr.max_level=0",
            "amr.plot_files_output=0", "amr.checkpoint_files_output=0",
            "amr.v=0", "pelec.v=0", "pelec.sum_interval=-1",
            "max_step=1804", "pelec.fixed_dt=1.e-8", "pelec.init_shrink=1",
            "tracer.enabled=1", "tracer.seed_x=0.25", "tracer.p0=0.5",
            "tracer.T_comb=0", "tracer.shock_window=5.e-6",
            "tracer.seed_interval=1.304e-5",
            f"tracer.sample_interval={stride}.e-8")
        data = read(directory)
        expected = {(i // stride, batch, 0)
                    for batch, start in enumerate((0, 1304))
                    for i in range(start, start+501, stride)}
        assert data.keys() == expected
        for (i, _, _), row in data.items():
            assert abs(row[1] - i*stride*1.e-8) < 1.e-16
    print("Long aligned clock: both 5 us windows include their endpoints")


def uniform(directory, sod, alt):
    xs = [.0031, .3487, .4253, .5831, .9787]
    options = (["amr.ref_ratio=4 2", "tagging.band.end_time=0.29",
                "tracer.interpolation=cic", "tracer.integrator=midpoint"]
               if alt else [])
    run(directory, sod, "sod-1.inp", 2, "max_step=500", "stop_time=0.5",
        "amr.plot_files_output=0", "amr.n_cell=64 16", "amr.max_grid_size=16",
        "amr.regrid_int=1 1", "amr.n_error_buf=1 1", "pelec.change_max=1.2",
        "pelec.init_shrink=0.8", "geometry.is_periodic=1 1",
        "pelec.lo_bc=Interior Interior", "pelec.hi_bc=Interior Interior",
        "prob.rho_r=1", "prob.p_r=1", "prob.u_l=2", "prob.u_r=2",
        "tagging.refinement_indicators=band", "tagging.band.in_box_lo=0.425 0.0",
        "tagging.band.in_box_hi=0.575 0.25", "tracer.enabled=1",
        "tracer.seed_x=" + " ".join(map(str, xs)), "tracer.ny=3",
        "tracer.sample_interval=0.01", *options)
    data = read(directory)
    assert len(data) == 765 and {r[7] for r in data.values()} == {0, 1, 2}
    assert any(int(r[8]) & 1 for r in data.values())
    errors = []
    for i in range(51):
        for s in range(15):
            row = data[i, 0, s]
            assert abs(row[1] - .01 * i) < 1.e-14
            assert abs(row[10] - (s % 3 + .5) * .25 / 3) < 1.e-13
            assert row[2:4] == data[0, 0, s][2:4]
            if alt and i > 31:
                assert row[7] == 0  # the two finer levels have disappeared
            errors.append(abs(row[9] - (xs[s // 3] + .02 * i) % 1))
    assert max(errors) < 1.e-12, max(errors)
    mode = "CIC/midpoint" if alt else "WENO5/CN"
    print(f"{mode}, periodic AMR: {len(data)} records, max x error {max(errors):.3g}")


def windows(directory, sod):
    run(directory, sod, "sod-1.inp", 2, "amr.max_level=0", "stop_time=0.08",
        "max_step=100", "amr.plot_files_output=0", "prob.u_l=1", "prob.u_r=1",
        "prob.rho_r=1", "prob.p_r=1", "pelec.hi_bc=FOExtrap SlipWall",
        "tracer.enabled=1", "tracer.seed_x=0.42 0.986", "tracer.seed_y=0.11",
        "tracer.seed_start=0.005", "tracer.seed_interval=0.02",
        "tracer.seed_stop=0.045", "tracer.sample_interval=0.005",
        "tracer.sample_start=0.01", "tracer.sample_stop=0.06",
        "tracer.record_delay=0.01", "tracer.record_duration=0.01",
        "tracer.max_age=0.03")
    data = read(directory)
    expected = {(i, b, 0) for b in range(3) for i in range(1 + 4*b, 4 + 4*b)
                if i <= 10} | {(1 + 4*b, b, 1) for b in range(3)}
    assert data.keys() == expected, data.keys() ^ expected
    print("Injection, sample windows, retirement and nonperiodic exit OK")


def pressure_windows(directory, sod):
    """Compare the online latch/stop rules to a scan of the unfiltered series."""
    folder = directory / "events"
    folder.mkdir()
    for name in ("sod-1.inp", "tracer-window.inp"):
        shutil.copy(ROOT / "Exec/RegTests/Sod" / name, folder)
    inp = "tracer-window.inp"
    lines = (folder / inp).read_text().splitlines()
    exclude = ("tracer.p0", "tracer.pressure_rtol", "tracer.shock_window",
               "tracer.T_comb", "tracer.comb_window", "tracer.pretrigger")
    (folder / "all.inp").write_text(
        "\n".join(line for line in lines if not line.startswith(exclude)) + "\n")
    run(folder, sod, "all.inp", 2, "amr.checkpoint_files_output=0",
        "tracer.output_interval=1.e-4")
    all_rows = read(folder)
    assert len(all_rows) == 1110
    run(folder, sod, inp, 2, "amr.check_int=8")
    data = read(folder)

    def check(selected, temp, prior):
        expected = set()
        for seed in range(10):
            trajectory = [all_rows[i, 0, seed] for i in range(111)]
            first = next((i for i, row in enumerate(trajectory)
                          if row[15] > 1.01e6), None)
            if first is None:
                continue
            shock = trajectory[first][1]
            hot = next((row[1] for row in trajectory[first:]
                        if row[14] >= temp and row[1] <= shock + 10.e-6 + 1.e-18), -1)
            end = min(shock + 10.e-6, hot + 5.e-6 if hot >= 0 else math.inf)
            for i in range(max(0, first - prior), 111):
                key = i, 0, seed
                if trajectory[i][1] > end + 1.e-18:
                    break
                expected.add(key)
                row = selected[key]
                assert row[:17] == trajectory[i], key
                times = (-1, -1, -1) if i < first else (
                    shock, hot if trajectory[i][1] >= hot else -1,
                    end if trajectory[i][1] >= hot else shock + 10.e-6)
                assert all(math.isclose(a, b, abs_tol=1.e-18)
                           for a, b in zip(row[17:], times)), (key, row, times)
        assert selected.keys() == expected

    check(data, 1700, 1)
    assert data[0, 0, 0][-3:] == (0, 0, 5.e-6)
    assert not any(s >= 8 for _, _, s in data)
    # Rewind to the sample just before seed 2 triggers, then to a live
    # post-combustion window. The output cadence may change on restart.
    assert data[8, 0, 2][-3:] == (-1, -1, -1)
    for step in (8, 16):
        run(folder, sod, inp, 1, f"amr.restart=chk{step:05d}",
            "amr.checkpoint_files_output=0", "tracer.output_interval=3.e-6")
        assert read(folder) == data
    run(folder, sod, inp, 2, "tracer.T_comb=1.e6", "tracer.pretrigger=0",
        "amr.checkpoint_files_output=0", "tracer.output_interval=2.e-7")
    check(read(folder), 1.e6, 0)
    print("Pressure and temperature windows, pre-trigger, buffering and restart OK")


def reacting(directory, tg):
    for name in ("tgreact.inp", "profiles.dat"):
        shutil.copy(ROOT / "Exec/RegTests/TGReact" / name, directory)
    run(directory, tg, "tgreact.inp", 2, "max_step=8", "amr.plot_files_output=0",
        "amr.checkpoint_files_output=0", "amr.max_level=1", "amr.ref_ratio=2",
        "amr.blocking_factor=8", "amr.max_grid_size=16", "amr.regrid_int=1",
        "tagging.refinement_indicators=band", "tagging.band.in_box_lo=0.25 0.0",
        "tagging.band.in_box_hi=0.37 0.63", "tracer.enabled=1",
        "tracer.seed_x=0.08 0.315 0.5", "tracer.ny=8",
        "tracer.sample_interval=2.5e-8")
    data = read(directory)
    assert len(data) >= 48 and {r[7] for r in data.values()} == {0, 1}
    # Molecular weights from the LiDryer mechanism, in its native species order.
    weights = (2.016, 31.998, 18.015, 1.008, 15.999, 17.007, 33.006, 34.014, 28.014)
    for row in data.values():
        assert len(row) == 25 and min(row[16:]) >= 0
        assert abs(sum(row[16:]) - 1) < 1.e-12
        inv_mw = sum(y / mw for y, mw in zip(row[16:], weights))
        assert math.isclose(row[15], row[13] * row[14] * 8.31446261815324e7 * inv_mw,
                            rel_tol=1.e-12)
    assert any(abs(r[10] - data[0, 0, s][10]) > 1.e-8
               for (_, _, s), r in data.items())
    print(f"TGReact, two levels, nine species: {len(data)} records OK")


def negative_y(directory, tg):
    # A controlled TGReact profile at t=0. No chemistry or flow advance.
    folder = directory / "negative-y"
    folder.mkdir()
    inp = "tgreact.inp"
    shutil.copy(ROOT / "Exec/RegTests/TGReact" / inp, folder)
    with (ROOT / "Exec/RegTests/TGReact/profiles.dat").open() as f:
        rows = list(csv.reader(f))
    for row in rows[1:]:
        row[6:] = ["-1e-8", "0.25", "0.75000001"] + ["0"] * 6
    with (folder / "profiles.dat").open("w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(rows)
    opts = ("max_step=0", "pelec.do_react=0", "amr.plot_files_output=0",
            "amr.checkpoint_files_output=0", "tracer.enabled=1",
            "tracer.seed_x=0.315", "tracer.sample_interval=1.e-8")
    for mode in ("weno5", "cic"):
        run(folder, tg, inp, 1, *opts, "tracer.negative_y_tol=2.e-8",
            f"tracer.interpolation={mode}")
        row = read(folder)[0, 0, 0]
        assert int(row[8]) & 32 and not (int(row[8]) & 8)
        assert row[16] == 0 and abs(sum(row[16:]) - 1) < 1.e-14
        assert abs(row[17] - 0.25 / 1.00000001) < 1.e-14

    # Even an omitted species must be named when linear interpolation fails.
    for args, expected in [
            (("tracer.species=O2",), "Y(H2)=-"),
            (("tracer.negative_y_tol=-1",), "tracer.negative_y_tol must be")]:
        result = subprocess.run(
            ["mpiexec", "-n", "1", str(tg), inp, *opts, *args], cwd=folder,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=180)
        assert result.returncode and expected in result.stdout, result.stdout[-3000:]
    print("Negative mass fraction clipping, normalization and diagnostics OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sod", type=Path)
    parser.add_argument("--tgreact", type=Path)
    args = parser.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    sod = args.sod.resolve()
    with tempfile.TemporaryDirectory(prefix="pelec-tracers-") as folder:
        directory = Path(folder)
        for name in ("sod-1.inp", "tracers.inp"):
            shutil.copy(ROOT / "Exec/RegTests/Sod" / name, directory)
        shock_and_restart(directory, sod)
        passive(directory, sod)
        aligned_clock(directory, sod)
        uniform(directory, sod, False)
        uniform(directory, sod, True)
        windows(directory, sod)
        pressure_windows(directory, sod)
        if args.tgreact:
            reacting(directory, args.tgreact.resolve())
            negative_y(directory, args.tgreact.resolve())


if __name__ == "__main__":
    main()
