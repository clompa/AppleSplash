"""Run from the worktree: python -m mesh_sampling inspect REQUEST.json."""
import argparse
import json
from pathlib import Path
import sys
from .asset_io import inspection_asset, inset_asset, sample_asset
from .config import Request

ROOT = Path(__file__).resolve().parents[1]


def main():
    """Keep CLI orchestration separate from mesh preparation and graphics."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    fixtures = commands.add_parser('fixtures', help='Generate project-owned box/sphere sources')
    fixtures.add_argument('--out', type=Path, default=ROOT / 'assets/sources/fixtures')
    inspect = commands.add_parser('inspect', help='Inspect geometry; no boundary samples yet')
    inspect.add_argument('request', type=Path)
    inspect.add_argument('--asset-root', type=Path, default=ROOT / 'assets/prepared/inspection')
    inspect.add_argument('--no-view', action='store_true', help='Print JSON without initializing graphics')
    inspect.add_argument('--screenshot', type=Path, help='Save one Polyscope frame and exit')
    inspect.add_argument('--backend', default='auto',
                         choices=['auto', 'openGL3_glfw', 'openGL3_egl', 'openGL_mock'])
    inset = commands.add_parser('inset', help='Construct and verify an inward surface; no samples yet')
    inset.add_argument('request', type=Path)
    inset.add_argument('--asset-root', type=Path, default=ROOT / 'assets/prepared/inset')
    inset.add_argument('--no-view', action='store_true')
    inset.add_argument('--screenshot', type=Path)
    inset.add_argument('--backend', default='auto',
                       choices=['auto', 'openGL3_glfw', 'openGL3_egl', 'openGL_mock'])
    sample = commands.add_parser('sample', help='Generate and verify libigl boundary surface samples')
    sample.add_argument('request', type=Path)
    sample.add_argument('--asset-root', type=Path, default=ROOT / 'assets/prepared/samples')
    sample.add_argument('--no-view', action='store_true')
    sample.add_argument('--screenshot', type=Path)
    sample.add_argument('--backend', default='auto',
                        choices=['auto', 'openGL3_glfw', 'openGL3_egl', 'openGL_mock'])
    args = parser.parse_args()
    if args.command == 'fixtures':
        from .fixtures import generate
        print(generate(args.out))
        return 0
    if args.no_view and args.screenshot:
        parser.error('--no-view and --screenshot cannot be combined')

    # Repeated inspection verifies and reuses the cached geometry. Invalid but
    # readable meshes still get diagnostic previews and a nonzero CLI exit status.
    request = Request.load(args.request)
    if args.command == 'sample':
        result = sample_asset(request, args.asset_root)
        print(json.dumps({'asset_directory': str(result.directory), 'cache_reused': result.reused,
                          **result.report}, indent=2, allow_nan=False))
        if not args.no_view:
            from .preview import show
            inset = result.inset
            show(inset.physical_vertices, inset.physical_faces, inset.inspection,
                 inset=inset, samples=result, screenshot=args.screenshot, backend=args.backend)
        return 0 if result.report['sampling_checks_passed'] else 1
    if args.command == 'inset':
        result = inset_asset(request, args.asset_root)
        print(json.dumps({'asset_directory': str(result.directory), 'cache_reused': result.reused,
                          **result.report}, indent=2, allow_nan=False))
        if not args.no_view:
            from .preview import show
            show(result.physical_vertices, result.physical_faces, result.inspection,
                 inset=result, screenshot=args.screenshot, backend=args.backend)
        return 0 if result.report['inset_checks_passed'] else 1
    vertices, faces, report, directory, reused = inspection_asset(request, args.asset_root)
    print(json.dumps({'asset_directory': str(directory), 'cache_reused': reused,
                      **report}, indent=2, allow_nan=False))
    if not args.no_view:
        from .preview import show
        show(vertices, faces, report, screenshot=args.screenshot, backend=args.backend)
    return 0 if report['solid_checks_passed'] else 1


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except (ValueError, OSError, KeyError, TypeError, ImportError, RuntimeError) as error:
        print(f'Mesh inspection failed: {error}', file=sys.stderr)
        raise SystemExit(1)
