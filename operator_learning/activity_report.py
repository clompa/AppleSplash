"""Quantify low-motion time without truncating recordings or certifying equilibrium."""
import argparse
import csv
import json
import math
from pathlib import Path


def report(records):
    meta=json.loads((records/'metadata.json').read_text())
    config=json.loads((records/'config.json').read_text())
    mass=meta['initial_fluid_mass']+sum(b['mass'] for b in meta['bodies'] if b['motion']=='dynamic')
    gravity=math.sqrt(sum(v*v for v in config['fluid']['gravity']))
    scale=mass*gravity*0.05
    if scale <= 0: raise ValueError('Positive mass/gravity scale required')
    edges=[0,.25,1,2,4,8]
    bins=[{'interval':[a,b],'seconds':0.0,'low_ke_seconds':0.0,'peak_normalized_ke':0.0}
          for a,b in zip(edges,edges[1:])]
    previous=0.0
    with (records/'diagnostics.csv').open() as f:
        for row in csv.DictReader(f):
            t=float(row['time']); energy=float(row['coupled_kinetic_energy'])/scale
            if not math.isfinite(t) or not math.isfinite(energy) or t < previous:
                raise ValueError('Invalid time/energy')
            for bucket in bins:
                lo,hi=bucket['interval']; weight=max(0.0,min(t,hi)-max(previous,lo))
                bucket['seconds']+=weight
                bucket['low_ke_seconds']+=weight*(energy < 1e-3)
                if weight: bucket['peak_normalized_ke']=max(bucket['peak_normalized_ke'],energy)
            previous=t
    for bucket in bins:
        bucket['low_ke_fraction']=bucket['low_ke_seconds']/bucket['seconds'] if bucket['seconds'] else None
    return {'normalization':'K_coupled / (M_total * |g| * 0.05 m)',
            'threshold':1e-3,'end_time':previous,'bins':bins,
            'meaning':'low kinetic energy only; not an equilibrium/stability certificate'}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('records',type=Path)
    print(json.dumps(report(p.parse_args().records),indent=2))
