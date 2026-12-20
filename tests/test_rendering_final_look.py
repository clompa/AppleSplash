"""Ensure the final appearance receipt detects drift before expensive jobs."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from rendering import final_look


class FrozenLookTests(unittest.TestCase):
    def test_receipt_accepts_exact_bytes_and_rejects_changed_material(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            material = root/'water.json'
            material.write_text('{"ior":1.333}\n')
            profile = root/'look.json'
            profile.write_text(json.dumps({'files_sha256':{
                'water.json':hashlib.sha256(material.read_bytes()).hexdigest()}}))
            with patch.object(final_look, 'ROOT', root), patch.object(final_look, 'PROFILE', profile):
                self.assertIn('files_sha256', final_look.load_look())
                material.write_text('{"ior":1.1}\n')
                with self.assertRaisesRegex(ValueError, 'Frozen look changed: water.json'):
                    final_look.load_look()

    def test_missing_asset_stops_verification(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            profile = root/'look.json'
            profile.write_text(json.dumps({'files_sha256':{'apple.json':'missing'}}))
            with patch.object(final_look, 'ROOT', root), patch.object(final_look, 'PROFILE', profile):
                with self.assertRaisesRegex(ValueError, 'Frozen look file missing'):
                    final_look.load_look()
