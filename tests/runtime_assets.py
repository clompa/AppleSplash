"""Run object examples from a cache-free checkout layout with frozen asset bundles."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    """Use only copied example configs/runtime assets, never assets/prepared/."""
    binary = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory(prefix="apple_runtime_assets_") as temporary:
        checkout = Path(temporary)
        scenes = checkout / "experiments/3d"
        scenes.mkdir(parents=True)
        shutil.copytree(ROOT / "assets/runtime", checkout / "assets/runtime")

        # Verify all exported file hashes before running the real C++ loader.
        # The original metadata and physical properties travel with each bundle.
        for metadata in sorted((checkout / "assets/runtime").glob("*/metadata.json")):
            report = json.loads(metadata.read_text())
            assert report["status"] == "completed"
            for name, expected in report["file_sha256"].items():
                actual = hashlib.sha256((metadata.parent / name).read_bytes()).hexdigest()
                assert actual == expected, (metadata, name)

        # Keep every scene's numerical settings, shortening only its duration to
        # one startup step. All relative paths resolve inside this copied layout.
        for shape in ("sphere", "apple"):
            for mode in ("fixed", "dynamic"):
                name = f"{mode}_{shape}_3d"
                config = json.loads((ROOT / f"experiments/3d/{name}.json").read_text())
                config["time"]["duration"] = config["time"]["initial_dt"]
                asset = (scenes / config["scene"]["objects"][0]["asset"]).resolve()
                assert asset.is_relative_to(checkout / "assets/runtime")
                source = scenes / f"{name}.json"
                source.write_text(json.dumps(config, indent=2) + "\n")
                output = checkout / "results" / name
                result = subprocess.run([str(binary), str(source), str(output)],
                                        cwd=checkout, capture_output=True, text=True)
                assert result.returncode == 0, result.stdout + result.stderr
                summary = json.loads((output / "summary.json").read_text())
                assert summary["status"] == "completed", summary

                # A recorded experiment also freezes its own portable asset copy.
                saved = json.loads((output / "config.json").read_text())
                recorded_asset = output / saved["scene"]["objects"][0]["asset"]
                assert recorded_asset.exists()
                assert not (checkout / "assets/prepared").exists()
    print("Four fixed/dynamic examples passed without a preparation cache")


if __name__ == "__main__":
    main()
