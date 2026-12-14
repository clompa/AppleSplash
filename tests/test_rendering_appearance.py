"""Optional appearance matching, copied texture integrity and portable paths."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from rendering.appearance import find_appearance, export_appearance, checked_files
from rendering.rendering_pipeline import sequence_object


class AppearanceTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.asset=self.root/'sources/apple'
        self.asset.mkdir(parents=True)
        (self.asset/'scene.gltf').write_text('{}')
        self.profile={'physical_source_sha256':'physical_hash','visual_scene':'scene.gltf',
                      'files':{'scene.gltf':hashlib.sha256(b'{}').hexdigest()}}
        (self.asset/'appearance.json').write_text(json.dumps(self.profile))

    def test_only_matching_physical_source_selects_appearance(self):
        with patch('rendering.appearance.ASSET_SOURCES', self.root/'sources'):
            self.assertIsNone(find_appearance('other_hash'))
            self.assertIsNone(find_appearance(None))
            self.assertEqual(find_appearance('physical_hash')['visual_scene'],'scene.gltf')

    def test_hash_mismatch_or_escaping_paths_fail(self):
        (self.asset/'scene.gltf').write_text('changed')
        with self.assertRaisesRegex(ValueError,'hash mismatch'):
            checked_files(self.asset,self.profile)
        bad={'visual_scene':'../outside','files':{'../outside':'hash'}}
        with self.assertRaises(ValueError):checked_files(self.asset,bad)

    def test_exported_appearance_and_sequence_paths_are_portable(self):
        out=self.root/'out'
        out.mkdir()
        with patch('rendering.appearance.ASSET_SOURCES',self.root/'sources'):
            exported=export_appearance(find_appearance('physical_hash'),out,0)
        self.assertNotIn('source_directory',exported)
        checked_files(out,exported)
        sequence=sequence_object({'mesh':'physical.obj','appearance':exported},Path('frame_000000'))
        self.assertEqual(sequence['appearance']['visual_scene'],
                         'frame_000000/objects/appearance_000/scene.gltf')
        self.assertTrue(all(name.startswith('frame_000000/')
                            for name in sequence['appearance']['files']))
