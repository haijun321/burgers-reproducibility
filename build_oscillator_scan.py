"""Reproduce the paper's equal-gain exact oscillator scan and figure."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def simulate():
    p = 20
    amplitude, beta, alpha, omega = 1.0, 0.7, 0.5, 1.0
    cap = amplitude / np.sqrt(p)
    a0, a1 = 0.25, 0.75
    dt = np.pi / (2 * omega)
    factor = beta * omega * (1 - np.exp(-alpha * dt)) / alpha
    embedding = np.tile(np.eye(3) * (1 / np.sqrt(p)), (p, 1))
    latent = np.tile([[amplitude], [0.0]], (1, p))
    truth0 = np.tile(embedding @ [[amplitude], [0], [0]], (1, p))
    truth1 = np.tile(embedding @ [[0], [amplitude], [0]], (1, p))
    alternative = np.tile(
        embedding @ [[amplitude], [0], [factor * amplitude**2]], (1, p))
    dirty0, dirty1 = truth0.copy(), truth1.copy()
    for j in range(p):
        dirty0[j*3:j*3+3, j] += cap * np.array([1, -2, 3])
        dirty1[j*3:j*3+3, j] += cap * np.array([-2, 3, -1])

    def loss(obs, forecast):
        group_norms = np.linalg.norm((obs-forecast).reshape(p, 3, p), axis=1)
        return np.minimum(cap, group_norms).mean()

    def scores(y0, y1, zv, zw):
        u, v = zv
        a, w = zw
        zeros = np.zeros(p)
        v0 = embedding @ np.vstack([u, v, beta*u*v])
        v1 = embedding @ np.vstack([-v, u, -beta*u*v])
        w0 = embedding @ np.vstack([a, zeros, w])
        w1 = embedding @ np.vstack([a, zeros, np.exp(-alpha*dt)*w + factor*a*a])
        return np.array([a0*loss(y0, v0)+a1*loss(y1, v1),
                         a0*loss(y0, w0)+a1*loss(y1, w1)])

    clean_scores = scores(truth0, truth1, latent, latent)
    gap = (clean_scores[1] - clean_scores[0]) / cap
    rows = []
    for placement in ('origin', 'target'):
        for count in range(p + 1):
            y0, y1 = dirty0.copy(), dirty1.copy()
            zv, zw = latent.copy(), latent.copy()
            exposure = count / p
            window_bound = 0.10 + 1.90*exposure
            weighted_bound = window_bound
            if placement == 'origin':
                y0[:, :count] = embedding @ [[0], [0], [amplitude]]
                # Solving the equal-gain trimmed problems at this burst
                # gives (0,0) for g_v since beta*A < 1, and (0,A) for g_w.
                zv[:, :count] = 0
                zw[:, :count] = [[0], [amplitude]]
            else:
                y1[:, :count] = alternative[:, :count]
                weighted_bound = 0.10 + 1.90*a1*exposure
            dirty = scores(y0, y1, zv, zw)
            assert np.max(np.abs(dirty-clean_scores))/cap <= weighted_bound/2 + 1e-12
            dirty_gap = (dirty[1] - dirty[0]) / cap
            rows.append(dict(
                placement=placement, burst_windows=count, clean_gap_over_M=gap,
                dirty_gap_over_M=dirty_gap, window_bound_sum_over_M=window_bound,
                weighted_bound_sum_over_M=weighted_bound,
                window_bound_certifies=int(gap > window_bound + 1e-12),
                weighted_bound_certifies=int(gap > weighted_bound + 1e-12),
                flipped=int(dirty_gap < -1e-12)))
    for placement, last in (('origin', 6), ('target', 9)):
        part = [row for row in rows if row['placement'] == placement]
        assert [r['burst_windows'] for r in part if r['window_bound_certifies']] == list(range(7))
        assert [r['burst_windows'] for r in part if r['weighted_bound_certifies']] == list(range(last+1))
        assert all(r['dirty_gap_over_M'] > 1e-12 for r in part if r['weighted_bound_certifies'])
    return rows


def render(rows, target):
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8.4,
                         'pdf.fonttype': 42, 'axes.spines.top': False,
                         'axes.spines.right': False})
    fig, axes = plt.subplots(1, 2, figsize=(7.25, 3.05), sharex=True, sharey=True)
    for ax, placement, title in zip(axes, ('origin', 'target'),
                                    ('(a) Encoding origins', '(b) Forecast targets')):
        block = [r for r in rows if r['placement'] == placement]
        x = [r['burst_windows'] for r in block]
        ax.axhline(0, color='#b0b0b0', linewidth=0.7, zorder=0)
        ax.plot(x, [r['clean_gap_over_M'] for r in block], color='#222222',
                linestyle=':', linewidth=1.4, label='Clean gap')
        ax.plot(x, [r['window_bound_sum_over_M'] for r in block],
                linestyle=(0, (5, 3)), color='#b2512c', linewidth=1.9,
                label='Window-wise bound sum')
        if placement == 'target':
            ax.plot(x, [r['weighted_bound_sum_over_M'] for r in block],
                    color='#175f89', linewidth=1.6, label='Target-weighted bound sum')
        else:
            ax.annotate('Bounds coincide', (14, 1.43), xytext=(8.5, 1.8),
                        fontsize=8, arrowprops={'arrowstyle': '-', 'color': '#555555'})
        ax.plot(x, [r['dirty_gap_over_M'] for r in block], color='#25664b',
                marker='o', markersize=2.4, linewidth=1.35, label='Contaminated gap')
        ax.set_title(title, loc='left', pad=7, fontweight='bold')
        ax.set_xlabel('Windows affected by bursts')
        ax.set_xticks([0, 5, 10, 15, 20])
        ax.set_ylim(-0.98, 2.12)
        ax.set_yticks([-0.5, 0, 0.5, 1, 1.5, 2])
        ax.set_xlim(0, 20)
    axes[0].set_ylabel('Score gap or bound sum, divided by $M$')
    handles, labels = axes[1].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncol=2, frameon=False,
               borderaxespad=0.2, columnspacing=2.0)
    fig.subplots_adjust(left=0.096, right=0.977, top=0.89, bottom=0.29, wspace=0.17)
    fig.savefig(target, bbox_inches='tight', pad_inches=0.055)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('figure', type=Path)
    parser.add_argument('csv', type=Path)
    args = parser.parse_args()
    rows = simulate()
    with args.csv.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    render(rows, args.figure)
