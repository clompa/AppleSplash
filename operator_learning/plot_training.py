"""Plot the readable JSONL learning history (uses the existing plotting Python)."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path, help='Directory containing history.jsonl')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Refusing to overwrite a plot')
    rows = [json.loads(line) for line in (args.run / 'history.jsonl').read_text().splitlines()]
    if not rows:
        parser.error('No completed validation measurements')
    steps = [row['step'] for row in rows]
    values = [row['validation'] for row in rows]
    figure, axes = plt.subplots(1, 3, figsize=(12, 3.5), constrained_layout=True)
    axes[0].semilogy(steps, [v['loss'] for v in values])
    axes[0].set_ylabel('Normalized fixed-pair loss')
    for key, label, color in [('water_position_rmse_m', 'Water', 'C0'),
                              ('sphere_center_error_m', 'Sphere', 'C1')]:
        axes[1].semilogy(steps, [1000*v[key] for v in values], label=label, color=color)
    axes[1].axhline(2.857, color='C0', linestyle='--', linewidth=1, label='Water gate')
    axes[1].axhline(1, color='C1', linestyle='--', linewidth=1, label='Sphere gate')
    axes[1].set_ylabel('Position error (mm)')
    axes[1].legend(fontsize=8)
    for key, label in [('water_velocity_rmse_m_s', 'Water'), ('sphere_velocity_error_m_s', 'Sphere')]:
        axes[2].semilogy(steps, [v[key] for v in values], label=label)
    axes[2].set_ylabel('Velocity error (m/s)')
    axes[2].legend(fontsize=8)
    for axis in axes:
        axis.set_xlabel('Optimizer updates')
        axis.grid(alpha=.2)
    figure.suptitle(args.run.name + ' — fixed-pair diagnostics')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.output, dpi=160)
    plt.close(figure)


if __name__ == '__main__':
    main()
