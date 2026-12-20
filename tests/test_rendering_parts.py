import json
from pathlib import Path
import tempfile
import unittest
from rendering.merge_render_parts import collect_parts


class PartTests(unittest.TestCase):
    def test_complete_ranges_ordering_and_rejections(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            parts = [root/'a', root/'b']
            for n, part in enumerate(parts):
                (part/'images').mkdir(parents=True)
                state = dict(status='rendered', completed_images=1, total_images=1,
                             frame_start=n, frame_end=n+1, full_total_images=2,
                             fps=30, samples=64, style='dark_studio', resolution_percentage=75,
                             script_sha256={'driver': 'same'}, sequence_sha256='same', blender_version='4.5')
                (part/'status.json').write_text(json.dumps(state))
                name = f'images/frame_{n:06d}.png'
                (part/name).touch()
                (part/'frame_mapping.json').write_text(json.dumps([{'image': name}]))
            _, frames = collect_parts(parts[::-1])
            self.assertEqual([p.name for p, _ in frames], ['frame_000000.png', 'frame_000001.png'])
            for invalid in ([parts[0]], [parts[0], parts[0]]):
                with self.assertRaises(ValueError):
                    collect_parts(invalid)
            state['samples'] = 32
            (parts[1]/'status.json').write_text(json.dumps(state))
            with self.assertRaises(ValueError):
                collect_parts(parts)
            state['samples'] = 64
            (parts[1]/'status.json').write_text(json.dumps(state))
            for part in parts:
                updated=json.loads((part/'status.json').read_text())
                updated.update(resolution_percentage=100,resolution=[1920,1080])
                (part/'status.json').write_text(json.dumps(updated))
            settings,_=collect_parts(parts)
            self.assertEqual(settings['resolution'],[1920,1080])
            updated['resolution']=[1280,720]
            (parts[1]/'status.json').write_text(json.dumps(updated))
            with self.assertRaises(ValueError):
                collect_parts(parts)
            (parts[1]/'images/frame_000001.png').unlink()
            with self.assertRaises(ValueError):
                collect_parts(parts)
