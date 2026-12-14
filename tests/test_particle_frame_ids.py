"""Permanent IDs may have gaps after removal; row order stays deterministic."""
from pathlib import Path
import tempfile
import unittest
import numpy as np
from rendering.rendering_pipeline import read_frame


class ParticleFrameIds(unittest.TestCase):
    def test_sparse_empty_and_invalid_ids(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / 'frames.csv').write_text('time,file\n0,frame.csv\n')
            frame = root / 'frame.csv'

            # Both a surviving nonzero first ID and gaps are legitimate.
            frame.write_text('id,x,y,z\n2,1,2,3\n7,4,5,6\n')
            positions, _, _ = read_frame(root, 0, 'native_3d')
            np.testing.assert_array_equal(positions, [[1, 2, 3], [4, 5, 6]])

            # No fluid is also a valid recorded state for particle visualization.
            frame.write_text('id,x,y,z\n')
            self.assertEqual(read_frame(root, 0, 'native_3d')[0].shape, (0, 3))

            for ids in ('2,2', '7,2', '-1,2', '1.5,2', 'nan,2'):
                first, second = ids.split(',')
                frame.write_text(f'id,x,y,z\n{first},1,2,3\n{second},4,5,6\n')
                with self.subTest(ids=ids), self.assertRaises(ValueError):
                    read_frame(root, 0, 'native_3d')


if __name__ == '__main__':
    unittest.main()
