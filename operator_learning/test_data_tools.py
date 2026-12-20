"""Run with python3 -m unittest discover -s operator_learning -p 'test_*.py'."""
import copy
import csv
import json
import math
import tempfile
import unittest
from pathlib import Path
from generate_dataset import generate, scene, ROOT
from audit_run import audit


class DataTools(unittest.TestCase):
    def test_design_is_reproducible_grouped_and_portable(self):
        with tempfile.TemporaryDirectory() as td:
            a, b = Path(td)/'a', Path(td)/'b'
            ma, mb = generate(a,'production'), generate(b,'production')
            self.assertEqual(ma['rows'],mb['rows'])
            self.assertEqual(ma['duration'],8.0)
            self.assertEqual(ma['campaign'],'gaot8s_rm1')
            self.assertEqual(len(ma['rows']),160)  # 96+16+16*3
            groups = {}
            for row in ma['rows']:
                groups.setdefault(row['group'],set()).add(row['split'])
                c = json.loads((a/row['config']).read_text())
                self.assertTrue((a/c['scene']['objects'][0]['asset']).resolve().is_file())
                dx = c['sampling']['particle_spacing']
                counts = [math.floor(v/dx+1e-9) for v in c['scene']['fluid_block']['max']]
                self.assertEqual(math.prod(counts),row['particle_count'])
                x,y,z = c['scene']['objects'][0]['position']
                self.assertTrue(.10 <= x <= .22 and .10 <= z <= .22)
                self.assertAlmostEqual(y-.16-.05,row['gap'])
            self.assertTrue(all(len(s)==1 for s in groups.values()))
            with self.assertRaises(ValueError): generate(a,'production')

    def test_pilot_covers_envelope(self):
        with tempfile.TemporaryDirectory() as td:
            m=generate(Path(td)/'pilot','pilot',duration=.02)
            self.assertEqual(len(m['rows']),27)
            self.assertEqual({r['gap'] for r in m['rows']},{.02,.06,.10})
            self.assertEqual({r['particle_count'] for r in m['rows']},{10976})

    def test_auditor_rejects_contaminated_and_mistimed_records(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)
            c=scene((.16,.16),.02,duration=.02)
            c['sampling']['expected_particle_count']=1
            c['particle_removal']['enabled']=False
            (p/'config.json').write_text(json.dumps(c))
            summary={'status':'completed','particle_count':1,'peak_compression_max':.001,
                     'fluid_object_peak_inside_count':0,'fluid_object_max_penetration':0}
            for k in ['density_nonconverged_steps','divergence_nonconverged_steps','wall_penetration_steps','rigid_contact_failures']: summary[k]=0
            (p/'summary.json').write_text(json.dumps(summary))
            (p/'frames.csv').write_text('time,file\n0,f0.csv\n0.02,f1.csv\n')
            body={'position':[0,0,0],'orientation':[1,0,0,0],'linear_velocity':[0,0,0],'angular_velocity':[0,0,0]}
            for i,t in enumerate([0,.02]):
                (p/f'f{i}.csv').write_text('id,x,y,z,vx,vy,vz,density,density_error,divergence,support,fluid_neighbors,boundary_neighbors\n0,0,0,0,0,0,0,1000,0,0,1,0,0\n')
                (p/f'f{i}_bodies.json').write_text(json.dumps({'time':t,'bodies':[body,body]}))
            self.assertTrue(audit(p)['accepted'])
            summary['removed_particle_count']=1
            (p/'summary.json').write_text(json.dumps(summary))
            self.assertFalse(audit(p)['accepted'])
            summary['removed_particle_count']=0
            summary['fluid_object_peak_inside_count']=1
            (p/'summary.json').write_text(json.dumps(summary))
            self.assertFalse(audit(p)['accepted'])
            summary['fluid_object_peak_inside_count']=0
            (p/'summary.json').write_text(json.dumps(summary))
            (p/'frames.csv').write_text('time,file\n0,f0.csv\n0.021,f1.csv\n')
            self.assertFalse(audit(p)['accepted'])


    def test_activity_uses_elapsed_time_not_frame_count(self):
        from activity_report import report
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)
            (p/'metadata.json').write_text(json.dumps({'initial_fluid_mass':1,'bodies':[]}))
            (p/'config.json').write_text(json.dumps({'fluid':{'gravity':[0,-1,0]}}))
            (p/'diagnostics.csv').write_text('time,coupled_kinetic_energy\n0,0\n0.1,0\n0.25,1\n')
            r=report(p)
            self.assertAlmostEqual(r['bins'][0]['low_ke_fraction'],0.4)
            self.assertIsNone(r['bins'][-1]['low_ke_fraction'])


if __name__ == '__main__': unittest.main()
