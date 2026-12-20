"""Compare direct and autonomous leads on validation, using one frozen checkpoint.

Loads the model once and reuses the normal evaluation functions. No optimization,
checkpoint changes or test trajectories. Numerical completion is not physical
acceptance; inspect the physical metrics even for the lowest position score.
"""
import argparse
import json
import time
from pathlib import Path

import numpy as np
import torch

from data import load_split
from evaluate import average_metrics, evaluate_trajectory
from export_dataset import DEFAULT_DATASET
from model import WaterSphereGAOT
from official import REVISION
from physics import PhysicsDiagnostics, file_hash


class Persistence(torch.nn.Module):
    """No learned parameters: keep the complete initial state unchanged."""
    def __init__(self, reference_on_device):
        super().__init__()
        self.register_buffer('q', reference_on_device, persistent=False)

    def forward(self, current, start, lead, center):
        return current


def summarize(results, probe_times=None):
    """Macro-average releases, never silently compare a failed partial horizon."""
    complete = all(row['completed'] for row in results)
    summary = {'completed_cases': sum(row['completed'] for row in results),
               'total_cases': len(results), 'position_score_m': None}
    if complete:
        means = [row['mean'] for row in results]
        if probe_times is not None:
            # Rounding is only for matching recorded timestamps, never for the
            # model's physical lead time. Clock accumulation errors are <1e-8 s.
            probes = {round(t, 8) for t in probe_times}
            means = []
            for row in results:
                selected = [frame for frame in row['frames'] if round(frame['time'], 8) in probes]
                if len(selected) != len(probes):
                    raise ValueError('A complete schedule is missing comparison timestamps')
                means.append(average_metrics([{k: v for k, v in frame.items() if k != 'time'}
                                              for frame in selected]))
        keys = means[0].keys()
        summary['mean'] = {key: float(np.mean([row[key] for row in means])) for key in keys}
        summary['position_score_m'] = (summary['mean']['water_position_rmse_m'] +
                                        summary['mean']['sphere_center_error_m'])
    return summary


def use_common_probes(report):
    """Rank only timestamps shared by every complete prediction schedule.

    For direct prediction, changing the requested output cadence cannot change
    the prediction at a fixed time. Comparing each cadence's own average would
    nevertheless give different errors just from sampling different moments.
    Preserve those original summaries, but use the common times for ranking.
    """
    rows = report['schedules'] + report['persistence']
    sets = [{round(frame['time'], 8) for frame in case['frames']}
            for row in rows if all(case['completed'] for case in row['results'])
            for case in row['results']]
    if not sets:
        report['comparison_times_s'] = []
        return
    common = sorted(set.intersection(*sets))
    if not common:
        raise ValueError('Schedules have no shared comparison timestamps')
    report['comparison_times_s'] = common
    for row in rows:
        row.setdefault('all_saved_times_summary', row['summary'])
        row['summary'] = summarize(row['results'], common)
    candidates = [row for row in report['schedules'] if row['mode'] != 'teacher-forced' and
                  row['summary']['position_score_m'] is not None]
    if candidates:
        best = min(candidates, key=lambda row: row['summary']['position_score_m'])
        report['lowest_position_score'] = {'mode': best['mode'], 'lead_steps': best['lead_steps'],
                                           'score_m': best['summary']['position_score_m']}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkpoint', type=Path)
    parser.add_argument('--dataset', type=Path, default=DEFAULT_DATASET)
    parser.add_argument('--leads', type=int, nargs='+', default=[1, 2, 4, 8])
    parser.add_argument('--max-seconds', type=float, default=480)
    parser.add_argument('--report', type=Path, required=True)
    args = parser.parse_args()
    if args.report.exists() or not args.leads or min(args.leads) < 1 or args.max_seconds <= 0:
        parser.error('Use positive leads/time and a new report path')
    checksum = file_hash(args.checkpoint)
    checkpoint = torch.load(args.checkpoint, map_location='cpu', weights_only=False)
    if checkpoint['mode'] != 'train' or checkpoint['upstream_commit'] != REVISION:
        parser.error('This comparison requires final-mode weights from the pinned GAOT')
    # Hash once before evaluation, then again at the end: do not compare a file
    # that the active trainer might replace while this script is running.
    trajectories = load_split(args.dataset, 'validation')
    if len(trajectories) != 3 or any(t.metadata['campaign'] != checkpoint['campaign'] for t in trajectories):
        parser.error('Expected three validation releases from the checkpoint campaign')
    torch.set_num_threads(1)
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    model = WaterSphereGAOT(trajectories[0].reference, checkpoint['statistics'], checkpoint['config'], device)
    model.load_state_dict(checkpoint['model'])
    physics = PhysicsDiagnostics.load(args.dataset)
    started = time.monotonic()
    schedules = []
    report = {'checkpoint': str(args.checkpoint.resolve()), 'checkpoint_sha256': checksum,
              'step': checkpoint['step'], 'config': checkpoint['config'],
              'upstream_commit': REVISION, 'split': 'validation', 'schedules': schedules,
              'persistence': [],
              'note': 'Position-score ranking only; physical diagnostics can invalidate every candidate.'}
    args.report.parent.mkdir(parents=True, exist_ok=True)

    def save():
        temporary = args.report.with_suffix('.json.tmp')
        temporary.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
        temporary.replace(args.report)

    # Teacher forcing is deliberately separated from candidate autonomous modes.
    for mode, lead in [(mode, lead) for mode in ['direct', 'rollout'] for lead in args.leads] + [('teacher-forced', 2)]:
        if time.monotonic()-started > args.max_seconds:
            report['stopped_for_wall_time'] = True
            break
        results = [evaluate_trajectory(model, t, mode, lead, physics=physics) for t in trajectories]
        row = {'mode': mode, 'lead_steps': lead, 'summary': summarize(results), 'results': results}
        schedules.append(row)
        print(mode, lead, row['summary'], flush=True)
        save()  # Preserve complete schedules if the outer timeout later fires.
    # Match each saved-time grid rather than comparing different sampling cadences.
    baseline = Persistence(model.q)
    controls = [('rollout', lead) for lead in args.leads] + [('teacher-forced', 2)]
    for mode, lead in controls:
        if time.monotonic()-started > args.max_seconds:
            report['stopped_for_wall_time'] = True
            break
        results = [evaluate_trajectory(baseline, t, mode, lead, physics=physics) for t in trajectories]
        report['persistence'].append({'mode': mode, 'lead_steps': lead,
                                      'summary': summarize(results), 'results': results})
        save()
    use_common_probes(report)
    report['wall_seconds'] = time.monotonic()-started
    report['requested_schedules_complete'] = len(schedules) == 2*len(args.leads)+1
    report['persistence_leads_complete'] = sum(row['mode'] == 'rollout' for row in report['persistence']) == len(args.leads)
    report['teacher_forced_persistence_complete'] = any(row['mode'] == 'teacher-forced' for row in report['persistence'])
    report['checkpoint_unchanged'] = file_hash(args.checkpoint) == checksum
    save()
    if not report['checkpoint_unchanged']:
        raise RuntimeError('Checkpoint changed during evaluation; discard this comparison')


if __name__ == '__main__':
    main()
