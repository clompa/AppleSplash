"""Launch one named experiment, optionally detached; never queue subsequent runs.

  python3 scripts/experiment.py list
  python3 scripts/experiment.py start 01_hydrostatic
  python3 scripts/experiment.py status 01_hydrostatic
  python3 scripts/experiment.py plot 01_hydrostatic

Each outputs/ID folder owns its console.log, status.json, frozen simulator/input,
source snapshot and records/. The nested records/ directory lets the numerical
recorder retain its existing refusal to write into an already-existing directory.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def named_configs():
    """Find runnable configs; reference cases own shared names such as dam_break."""
    configs = {}
    for folder in ("reference_cases", "clompa_experiments", "3d"):
        base = ROOT / "experiments" / folder
        for path in sorted(base.rglob("*.json")):
            # Legacy inputs contain retired settings and remain an archive only.
            if "legacy" not in path.relative_to(base).parts:
                configs.setdefault(path.stem, path)
    return configs


def now():
    return datetime.now(timezone.utc).isoformat()


def write_status(run, values):
    """Atomic replacement keeps monitoring from observing partially written JSON."""
    temporary = run / "status.tmp"
    temporary.write_text(json.dumps(values, indent=2) + "\n")
    temporary.replace(run / "status.json")


def worker(run):
    """Supervise exactly one frozen simulator and preserve its final exit status."""
    state = json.loads((run / "status.json").read_text())
    state.update(state="starting", worker_pid=os.getpid(), started_at=now())
    write_status(run, state)
    try:
        # stdbuf makes C++ progress lines visible through a redirected console log.
        # No shell interpolation is involved; each argument is passed literally.
        command = [str(run / "simulator"), str(run / "input.json"), str(run / "records")]
        if shutil.which("stdbuf"):
            command = ["stdbuf", "-oL", "-eL", *command]
        # Enable useful parallelism without forming a machine-wide team by
        # default. Explicit shell/HPC settings always take precedence.
        env = dict(os.environ)
        env.setdefault("OMP_NUM_THREADS", "4")
        env.setdefault("OMP_DYNAMIC", "FALSE")
        process = subprocess.Popen(command, cwd=ROOT, env=env, stdin=subprocess.DEVNULL,
                                   stdout=sys.stdout, stderr=subprocess.STDOUT)
        state.update(state="running", simulator_pid=process.pid)
        write_status(run, state)
        code = process.wait()
        summary_path = run / "records/summary.json"
        summary = json.loads(summary_path.read_text()) if summary_path.exists() else {}
        state.update(state=summary.get("status", "failed"), exit_code=code, finished_at=now())
        if code != 0 and state["state"] in ("running", "completed"):
            state["state"] = "failed"
        write_status(run, state)
        return code
    except Exception as error:
        state.update(state="failed", error=str(error), finished_at=now())
        write_status(run, state)
        print(f"Supervisor error: {error}", flush=True)
        return 1


def launch(args):
    config = args.config or named_configs().get(args.experiment_id)
    if config is None:
        raise RuntimeError(f"Unknown experiment: {args.experiment_id}; use list or --config")
    config = config.resolve()
    if not config.is_file():
        raise RuntimeError(f"Config does not exist: {config}")
    definition = json.loads(config.read_text())  # Reject malformed JSON before acquiring a run folder.
    run = (args.output_root / args.experiment_id).resolve()
    run.parent.mkdir(parents=True, exist_ok=True)
    run.mkdir()  # Atomic ownership; existing experiments are never overwritten.
    state = {"experiment_id": args.experiment_id, "state": "preparing", "created_at": now(),
             "original_config": str(config), "records": str(run / "records")}
    write_status(run, state)
    try:
        # Finish preparation before detaching. Snapshot source and the executable
        # before the simulation, so later edits/rebuilds cannot change this run.
        shutil.copy2(config, run / "input.json")
        # A copied experiment has a new base directory. Resolve imported asset
        # paths against the ORIGINAL config before handing it to the simulator.
        # Recorder later freezes the verified assets inside records/ for replay.
        # Freeze the water input before detaching, just like the executable.
        # Its path originally belongs to the experiment file, not the run folder.
        water_path = definition.get("scene", {}).get("water_state")
        if water_path:
            source = (config.parent / water_path).resolve()
            frozen = run / "initial_water_state.json"
            shutil.copy2(source, frozen)
            definition["scene"]["water_state"] = str(frozen)
        mesh_objects = [obj for obj in definition.get("scene", {}).get("objects", [])
                        if obj.get("shape") == "mesh" and "asset" in obj]
        if mesh_objects:
            for obj in mesh_objects:
                obj["asset"] = str((config.parent / obj["asset"]).resolve())
        if mesh_objects or water_path:
            (run / "input.json").write_text(json.dumps(definition, indent=2) + "\n")
        with (run / "preparation.log").open("w") as log:
            if not args.no_build:
                env = dict(os.environ, BUILD_DIR=str(args.build_dir.resolve()))
                subprocess.run([str(ROOT / "scripts/build.sh")], cwd=ROOT, env=env,
                               stdout=log, stderr=subprocess.STDOUT, check=True)
            binary = args.build_dir.resolve() / "dam_break"
            shutil.copy2(binary, run / "simulator")
            subprocess.run([sys.executable, str(ROOT / "scripts/provenance.py"),
                            str(run), str(args.build_dir.resolve())], cwd=ROOT,
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        # Refuse a race with an external rebuild between copying and hashing.
        provenance = json.loads((run / "provenance.json").read_text())
        frozen_hash = hashlib.sha256((run / "simulator").read_bytes()).hexdigest()
        if frozen_hash != provenance["executable_sha256"]:
            raise RuntimeError("Build executable changed during preparation; start a new run ID")
        state["state"] = "prepared"
        write_status(run, state)

        # A new session and closed standard input detach the supervisor from this
        # terminal/tool call. Logs and status remain entirely inside this run.
        with (run / "console.log").open("a") as log:
            process = subprocess.Popen([sys.executable, "-u", str(Path(__file__).resolve()),
                                        "_worker", str(run)], cwd=ROOT,
                                       stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                                       start_new_session=True, close_fds=True)
        print(f"Started {args.experiment_id}; supervisor PID {process.pid}")
        print(f"Run folder: {run}")
        print(f"Monitor: python3 scripts/experiment.py status {args.experiment_id}")
        return 0 if args.action == "start" else process.wait()
    except Exception as error:
        state.update(state="preparation_failed", error=str(error), finished_at=now())
        write_status(run, state)
        raise


def status(run):
    state = json.loads((run / "status.json").read_text())
    # A killed supervisor cannot finalize status. Detect that without changing
    # the saved record or assuming a missing final summary means success.
    if state["state"] in ("starting", "running") and state.get("worker_pid"):
        try:
            os.kill(state["worker_pid"], 0)
        except ProcessLookupError:
            state["observed_state"] = "supervisor_not_running; inspect console.log"
    diagnostics = run / "records/diagnostics.csv"
    if diagnostics.exists():
        with diagnostics.open() as stream:
            last = None
            for row in csv.DictReader(stream):
                if row.get("time") and row.get("step"):
                    last = row
        if last:
            state["last_recorded_time"] = last["time"]
            state["last_recorded_step"] = last["step"]
    print(json.dumps(state, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("action", choices=("list", "start", "run", "status", "plot"))
    parser.add_argument("experiment_id", nargs="?")
    parser.add_argument("--config", type=Path, help="Override the named config (useful for smoke tests)")
    parser.add_argument("--output-root", type=Path, default=ROOT / "outputs")
    parser.add_argument("--build-dir", type=Path, default=ROOT / "build")
    parser.add_argument("--no-build", action="store_true", help="Use the existing build explicitly")
    args = parser.parse_args()
    if args.action == "list":
        for name, path in sorted(named_configs().items()):
            c = json.loads(path.read_text())
            print(f"{name}: {c['time']['duration']} s, fluid dx={c['sampling']['particle_spacing']} m"
                  f" ({path.relative_to(ROOT)})")
        return 0
    if not args.experiment_id or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", args.experiment_id):
        parser.error("Provide an experiment ID containing only letters, numbers, underscores or hyphens")
    if args.action in ("start", "run"):
        return launch(args)
    run = (args.output_root / args.experiment_id).resolve()
    if args.action == "status":
        status(run)
        return 0
    if json.loads((run / "status.json").read_text())["state"] in ("preparing", "prepared", "starting", "running"):
        raise RuntimeError("Wait for this experiment to finish before plotting")
    python = ROOT / ".venv/bin/python"
    return subprocess.run([str(python), str(ROOT / "scripts/plot.py"),
                           str(run / "records"), "--out", str(run / "plots")], cwd=ROOT).returncode


if __name__ == "__main__":
    try:
        if len(sys.argv) == 3 and sys.argv[1] == "_worker":
            raise SystemExit(worker(Path(sys.argv[2])))
        raise SystemExit(main())
    except Exception as error:
        print(f"Error: {error}", file=sys.stderr)
        raise SystemExit(1)
