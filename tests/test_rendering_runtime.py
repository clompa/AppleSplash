"""Check resource selection and portable encoder resolution without Blender."""
import os
from pathlib import Path
import unittest
from unittest.mock import patch

from rendering.render_movie import ffmpeg_executable
from rendering.scene_layout import render_threads


class RuntimeTests(unittest.TestCase):
    def test_threads_follow_allocation_with_explicit_override(self):
        with patch.dict(os.environ, {'SLURM_CPUS_PER_TASK': '8'}):
            self.assertEqual(render_threads(), 8)
            self.assertEqual(render_threads(2), 2)
        with patch.dict(os.environ, {}, clear=True):
            self.assertEqual(render_threads(), 4)

    def test_invalid_thread_counts_fail(self):
        for value in (0, -1, True, 1.5):
            with self.subTest(value=value), self.assertRaises(ValueError):
                render_threads(value)
        with patch.dict(os.environ, {'SLURM_CPUS_PER_TASK': 'invalid'}):
            with self.assertRaises(ValueError):
                render_threads()

    def test_pinned_encoder_fallback_is_executable(self):
        # Hide only the PATH lookup; still resolve and execute the packaged binary.
        import shutil
        import subprocess
        which = shutil.which
        with patch('rendering.render_movie.shutil.which',
                   side_effect=lambda value: None if value == 'ffmpeg' else which(value)):
            binary = ffmpeg_executable()
        self.assertTrue(Path(binary).is_absolute())
        subprocess.run([binary, '-version'], check=True, stdout=subprocess.DEVNULL)

    def test_explicit_missing_encoder_does_not_silently_fallback(self):
        with self.assertRaises(ValueError):
            ffmpeg_executable('/nonexistent/apple-ffmpeg')
