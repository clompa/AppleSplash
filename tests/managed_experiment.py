"""Check background survival, output ownership, and a real short recording."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
LAUNCHER = ROOT / "scripts/experiment.py"


def main():
    binary = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory(prefix="apple_managed_experiment_") as temporary:
        work = Path(temporary)
        config = work / "input.json"
        config.write_text(json.dumps({
            "scene": {"fluid_block": {"min": [0.3, 0.3], "max": [0.4, 0.4]}},
            "fluid": {"gravity": [0, 0]}, "time": {"duration": 0.001},
            "boundaries": {"inward_offset_ratio": 1.3}}))

        def launch(action, name, build):
            return subprocess.run([sys.executable, str(LAUNCHER), action, name,
                                   "--config", str(config), "--build-dir", str(build),
                                   "--output-root", str(work / "results"), "--no-build"],
                                  text=True, capture_output=True)

        # A delayed stand-in isolates supervision from physics and remains alive
        # after the launch command exits. All of its output must stay in one folder.
        fake = work / "build"
        fake.mkdir()
        program = fake / "dam_break"
        program.write_text("""#!/usr/bin/env python3
import json, pathlib, sys, time
out = pathlib.Path(sys.argv[2]); out.mkdir()
(out/'summary.json').write_text(json.dumps({'status':'running'}))
print('begin', flush=True)
time.sleep(0.7)
(out/'summary.json').write_text(json.dumps({'status':'completed','time':0.001}))
print('end', flush=True)
""")
        program.chmod(0o755)
        result = launch("start", "detached", fake)
        assert result.returncode == 0, result.stderr
        run = work / "results/detached"
        # Preparation completes before return; the worker independently finalizes.
        assert (run / "source/src/config.cpp").exists()
        for _ in range(200):
            state = json.loads((run / "status.json").read_text())
            if state["state"] in ("completed", "failed"):
                break
            time.sleep(0.02)
        assert state["state"] == "completed" and state["exit_code"] == 0
        assert "begin" in (run / "console.log").read_text()
        assert "end" in (run / "console.log").read_text()
        assert (run / "input.json").read_bytes() == config.read_bytes()
        assert hashlib.sha256((run / "simulator").read_bytes()).digest() == hashlib.sha256(program.read_bytes()).digest()

        # Starting an existing ID must not change even its logs or status file.
        before = {p.relative_to(run): p.read_bytes() for p in run.rglob("*") if p.is_file()}
        assert launch("start", "detached", fake).returncode != 0
        after = {p.relative_to(run): p.read_bytes() for p in run.rglob("*") if p.is_file()}
        assert before == after

        # The same launcher must work with the actual recorder's new-directory rule.
        result = launch("run", "real", binary.parent)
        assert result.returncode == 0, result.stdout + result.stderr
        real = work / "results/real"
        assert json.loads((real / "status.json").read_text())["state"] == "completed"
        assert (real / "records/diagnostics.csv").exists()
        assert (real / "records/config.json").exists()
        assert (real / "provenance.json").exists()
        # A moved input.json must resolve mesh paths from the original experiment
        # folder. The stand-in isolates this launch concern from asset validation.
        mesh_scene = {"dimension": 3, "scene": {"objects": [
            {"shape": "mesh", "asset": "prepared/sphere/metadata.json"}]}}
        config.write_text(json.dumps(mesh_scene))
        result = launch("run", "relative_mesh", fake)
        assert result.returncode == 0, result.stdout + result.stderr
        copied = json.loads((work / "results/relative_mesh/input.json").read_text())
        assert copied["scene"]["objects"][0]["asset"] == str(work / "prepared/sphere/metadata.json")
        assert json.loads(config.read_text()) == mesh_scene  # Source remains untouched.
        assert sorted(p.name for p in (work / "results").iterdir()) == ["detached", "real", "relative_mesh"]
    print("Managed launcher: detached survival, frozen inputs, overwrite refusal and real recording passed")


if __name__ == "__main__":
    main()
