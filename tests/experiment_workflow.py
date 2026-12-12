"""Exercise real launcher output creation without a nested build."""
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    binary = Path(sys.argv[1]).resolve()
    root = Path(__file__).resolve().parents[1]
    env = dict(os.environ, BUILD_DIR=str(binary.parent))
    with tempfile.TemporaryDirectory(prefix="apple_workflow_") as temporary:
        work = Path(temporary)
        config = work / "scene.json"
        config.write_text(json.dumps({
            "scene": {"fluid_block": {"min": [0, 0], "max": [0.1, 0.1]}},
            "sampling": {"particle_spacing": 0.025},
            "boundaries": {"sample_spacing": 0.025},
            "fluid": {"gravity": [0, 0]},
            "time": {"duration": 0.002},
            "output": {"write_frames": False},
        }))

        def launch(scene, output):
            return subprocess.run(
                [str(root / "scripts/run_experiment.sh"), "--no-build", str(scene), str(output)],
                cwd=work, env=env, text=True, capture_output=True,
            )

        # Relative path, missing parent, spaces, and repeated trailing separators.
        run = work / "nested" / "new run"
        result = launch(config, "nested/new run///")
        assert result.returncode == 0, result.stdout + result.stderr
        assert json.loads((run / "summary.json").read_text())["status"] == "completed"
        assert json.loads((run / "config.json").read_text())["boundaries"] == {
            "sample_spacing": 0.025, "inward_offset_ratio": 1.3}
        assert json.loads((run / "metadata.json").read_text())["boundary_model"] == "akinci2012_static"
        metadata = json.loads((run / "metadata.json").read_text())
        assert metadata["boundary_target_spacing"] == 0.025
        assert metadata["boundary_inward_offset"] == 0.0325
        assert len((run / "diagnostics.csv").read_text().splitlines()) == 4
        assert (run / "provenance.json").is_file()
        assert (run / "source/src/simulation.cpp").is_file()
        assert "Configuring done" not in result.stdout

        def check_summary(directory, output):
            summary = json.loads((directory / "summary.json").read_text())
            with (directory / "diagnostics.csv").open() as stream:
                rows = [{key: float(value) if value else None for key, value in row.items()}
                        for row in csv.DictReader(stream)]
            steps = [row for row in rows if row["step"] > 0]
            assert all(math.isclose(row["density_contact_delta_ke"] + row["divergence_contact_delta_ke"] + row["post_advection_contact_delta_ke"],
                                    row["contact_delta_ke"], rel_tol=1e-10, abs_tol=1e-12)
                       for row in rows)

            def near(key, expected):
                actual = summary[key]
                assert math.isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-12), (key, actual, expected)

            near("initial_energy", rows[0]["total_energy"])
            near("final_energy", rows[-1]["total_energy"])
            near("final_energy_change", rows[-1]["energy_change"])
            if abs(summary["initial_energy"]) <= 1e-12:
                assert summary["final_energy_change_percent"] is None
                assert "n/a (initial energy approximately zero)" in output
            else:
                percent = 100 * rows[-1]["energy_change"] / abs(rows[0]["total_energy"])
                near("final_energy_change_percent", percent)
                assert f"{percent:+.3f}%" in output
            for field in ["compression_mean", "compression_max", "divergence_rms"]:
                near("peak_" + field, max(row[field] for row in rows))
            near("final_divergence_rms", rows[-1]["divergence_rms"])
            near("max_courant_number", max(row["courant_number"] for row in rows))
            assert summary["recorded_steps"] == len(steps)
            assert summary["wall_seconds"] >= 0
            assert "Experiment summary: " + summary["status"] in output
            if steps:
                near("min_dt", min(row["dt"] for row in steps))
                near("max_dt", max(row["dt"] for row in steps))
            else:
                assert summary["min_dt"] is None and summary["max_dt"] is None
                assert "n/a (no recorded steps)" in output
            for solver in ["density", "divergence"]:
                near("mean_" + solver + "_iterations",
                     sum(row[solver + "_iterations"] for row in steps) / len(steps) if steps else 0)
                near("max_" + solver + "_iterations",
                     max((row[solver + "_iterations"] for row in steps), default=0))
                near(solver + "_nonconverged_steps",
                     sum(row[solver + "_converged"] == 0 for row in rows))
            return summary

        # Density-only recordings retain raw measurements, but mark an unexecuted
        # divergence solver as n/a and never count it as a failed solve.
        density_only_config = work / "density_only.json"
        disabled = json.loads(config.read_text())
        disabled["solver"] = {"divergence_correction": False}
        density_only_config.write_text(json.dumps(disabled))
        density_only_run = work / "density only"
        result_off = launch(density_only_config, density_only_run)
        assert result_off.returncode == 0, result_off.stdout + result_off.stderr
        off_summary = check_summary(density_only_run, result_off.stdout)
        assert off_summary["divergence_correction"] is False
        assert off_summary["divergence_nonconverged_steps"] == 0
        assert "convergence n/a" in result_off.stdout
        with (density_only_run / "diagnostics.csv").open() as stream:
            for row in csv.DictReader(stream):
                assert row["divergence_converged"] == ""
                assert row["divergence_pressure_residual"] == ""
                assert float(row["divergence_iterations"]) == 0
                assert float(row["divergence_projection_delta_ke"]) == 0

        # Zero initial energy must produce n/a rather than divide by zero.
        check_summary(run, result.stdout)

        # A rejected rerun must leave every file unchanged, including provenance.
        before = {p.relative_to(run): p.read_bytes() for p in run.rglob("*") if p.is_file()}
        result = launch(config, str(run) + "/")
        assert result.returncode != 0 and "Refusing to overwrite" in result.stderr
        after = {p.relative_to(run): p.read_bytes() for p in run.rglob("*") if p.is_file()}
        assert before == after

        empty = work / "existing empty"
        empty.mkdir()
        assert launch(config, str(empty) + "/").returncode != 0
        assert not list(empty.iterdir())

        # Isolate plot dispatch from uv/dependency installation: the existing
        # plotting wrapper must receive this run, in either option order.
        mock_bin = work / "mock bin"
        mock_bin.mkdir()
        mock_uv = mock_bin / "uv"
        mock_uv.write_text('#!/bin/sh\nprintf "%s\\n" "$@" > "$PLOT_CALL_LOG"\n')
        mock_uv.chmod(0o755)
        plot_log = work / "plot call.txt"
        plot_env = dict(env, PATH=str(mock_bin) + os.pathsep + env["PATH"],
                        PLOT_CALL_LOG=str(plot_log))
        for index, flags in enumerate((["--plot", "--no-build"], ["--no-build", "--plot"])):
            plotted = work / f"plotted {index}"
            result = subprocess.run(
                [str(root / "scripts/run_experiment.sh"), *flags, str(config), str(plotted)],
                cwd=work, env=plot_env, text=True, capture_output=True)
            assert result.returncode == 0, result.stdout + result.stderr
            assert plot_log.read_text().splitlines()[-1] == str(plotted)
            plot_log.unlink()

        # A simulator failure must preserve its exit status and skip plotting.
        result = subprocess.run(
            [str(root / "scripts/run_experiment.sh"), "--plot", "--no-build",
             str(work / "missing.json"), str(work / "failed plot")],
            cwd=work, env=plot_env, text=True, capture_output=True)
        assert result.returncode != 0
        assert not plot_log.exists()

        # Initialization failure must not leave a provenance-only output directory.
        failed = work / "failed run"
        result = launch(work / "missing.json", str(failed) + "/")
        assert result.returncode != 0
        assert not failed.exists()

        # Also test the binary directly: the shell must not conceal a C++ path bug.
        direct = work / "direct run"
        result = subprocess.run([str(binary), str(config), str(direct) + "/"],
                                capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
        assert (direct / "diagnostics.csv").is_file()

        # A fixed circle survives resolved-config recording and reload. Filtering
        # the initial lattice must preserve contiguous IDs and report actual mass.
        circle = json.loads(config.read_text())
        circle["scene"]["fluid_block"] = {"min": [0.1, 0.1], "max": [0.4, 0.4]}
        circle["scene"]["objects"] = [{"id": "circle", "shape": "circle", "motion": "static",
            "position": [0.25, 0.25], "radius": 0.08, "density": 600, "angle": 0.2}]
        circle["output"]["write_frames"] = True
        circle_config = work / "fixed_circle.json"
        circle_config.write_text(json.dumps(circle))
        circle_run = work / "fixed circle"
        result = launch(circle_config, circle_run)
        assert result.returncode == 0, result.stdout + result.stderr
        resolved = json.loads((circle_run / "config.json").read_text())
        metadata = json.loads((circle_run / "metadata.json").read_text())
        count = metadata["particle_count"]
        assert 0 < count < metadata["candidate_particle_count"]
        assert metadata["initial_excluded_particle_count"] == metadata["candidate_particle_count"] - count
        assert resolved["sampling"]["expected_particle_count"] == count

        # Verify the actual saved frame, rather than only trusting the metadata.
        with (circle_run / "frames/frame_000000.csv").open() as stream:
            frame = list(csv.DictReader(stream))
        assert [int(row["id"]) for row in frame] == list(range(count))
        assert all(math.hypot(float(row["x"])-0.25, float(row["y"])-0.25) >= 0.0925 for row in frame)
        assert math.isclose(metadata["initial_fluid_mass"], count * metadata["particle_mass"])
        rerun = work / "fixed circle round trip"
        result = launch(circle_run / "config.json", rerun)
        assert result.returncode == 0, result.stdout + result.stderr
        assert (rerun / "frames/frame_000000.csv").read_bytes() == (circle_run / "frames/frame_000000.csv").read_bytes()

        # Exercise the executable's dimension dispatch through the real launcher,
        # not only a direct Simulation<3> unit test. Keep the fixture short.
        three_d = work / "water3d.json"
        three_d.write_text(json.dumps({
            "dimension": 3,
            "scene": {"tank": {"min": [0, 0, 0], "max": [0.2, 0.3, 0.2]},
                      "fluid_block": {"min": [0, 0, 0], "max": [0.2, 0.1, 0.2]}},
            "sampling": {"particle_spacing": 0.025},
            "boundaries": {"sample_spacing": 0.025},
            "time": {"duration": 0.002, "initial_dt": 0.001, "max_dt": 0.001},
            "output": {"write_frames": True, "frame_interval": 0.001},
        }))
        three_d_run = work / "water3d"
        result = launch(three_d, three_d_run)
        assert result.returncode == 0, result.stdout + result.stderr
        assert json.loads((three_d_run / "summary.json").read_text())["status"] == "completed"
        assert json.loads((three_d_run / "config.json").read_text())["dimension"] == 3
        header = (three_d_run / "frames/frame_000000.csv").read_text().splitlines()[0]
        assert header.startswith("id,x,y,z,vx,vy,vz,")

        # Nonzero energy and changing timesteps: compare every aggregate to the CSV.
        energy_config = json.loads(config.read_text())
        energy_config["scene"] = {"fluid_block": {"min": [0.3, 0.3], "max": [0.4, 0.4]},
                                  "initial_velocity": [0.2, 0.1]}
        energy_config["fluid"]["gravity"] = [0, -9.81]
        energy_config["time"] = {"duration": 0.0055, "adaptive": True}
        config.write_text(json.dumps(energy_config))
        energy_run = work / "energy run"
        result = launch(config, energy_run)
        assert result.returncode == 0, result.stdout + result.stderr
        summary = check_summary(energy_run, result.stdout)
        assert summary["final_energy_change_percent"] < 0
        assert summary["min_dt"] < summary["max_dt"]

        # An iteration-cap failure must remain visible in the terminal and exit status.
        failing = json.loads(config.read_text())
        failing["scene"] = {"fluid_block": {"min": [0, 0], "max": [0.25, 0.4]}}
        failing["time"] = {"duration": 0.02}
        failing["solver"] = {"max_iterations": 1, "min_density_iterations": 1,
                             "min_divergence_iterations": 1,
                             "density_tolerance": 1e-12, "divergence_tolerance": 1e-12}
        config.write_text(json.dumps(failing))
        capped_run = work / "capped run"
        result = launch(config, capped_run)
        assert result.returncode != 0
        summary = check_summary(capped_run, result.stdout)
        assert summary["status"] == "numerical_failure"
        assert summary["density_nonconverged_steps"] + summary["divergence_nonconverged_steps"] > 0

        # Failure before the first step still prints an honest partial summary.
        early = json.loads(json.dumps(energy_config))
        early["scene"]["initial_velocity"] = [1000, 0]
        early["time"] = {"duration": 0.01, "adaptive": True, "min_dt": 0.0005}
        config.write_text(json.dumps(early))
        early_run = work / "early failure"
        result = launch(config, early_run)
        assert result.returncode != 0
        summary = check_summary(early_run, result.stdout)
        assert summary["status"] == "failed" and summary["recorded_steps"] == 0
    print("Experiment launcher and trailing-slash regression checks passed")


if __name__ == "__main__":
    main()
