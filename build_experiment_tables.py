"""Recompute the split-replication tables directly from the archived CSVs."""

from collections import defaultdict
from csv import DictReader
from io import TextIOWrapper
from pathlib import Path
from zipfile import ZipFile
from math import isclose
import argparse

M_GROUP = 'preclean_group'
M_ORD = 'preclean_ordinary'
SCENARIOS = dict(clean='Clean', spatial='Spatial', joint='Joint',
                 iid_joint='Permuted support')


def read_rows(zip_path, names):
    if zip_path.is_dir():
        result = {}
        for name in names:
            with (zip_path/(name+'.csv')).open(encoding='utf-8-sig', newline='') as stream:
                result[name] = list(DictReader(stream))
        return result
    with ZipFile(zip_path) as archive:
        result = {}
        for name in names:
            member, = [entry for entry in archive.namelist()
                       if entry.endswith('/'+name+'.csv')]
            with archive.open(member) as stream:
                result[name] = list(DictReader(TextIOWrapper(stream, encoding='utf-8-sig')))
        return result


def fit_sequences(rows):
    paths = defaultdict(list)
    for row in rows:
        paths[row['scenario'], int(row['seed']), row['method']].append(
            (int(row['step']), int(row['direction'])))
    return {key: tuple(direction for _, direction in sorted(values))
            for key, values in paths.items()}


def means_by_fit(rows):
    fits = defaultdict(dict)
    for row in rows:
        fit = row['scenario'], int(row['r']), row['method']
        key = int(row['seed']), int(row['trajectory'])
        assert key not in fits[fit]
        fits[fit][key] = tuple(float(row[col]) for col in ('fieldError', 'phaseError'))
    return fits


def main_values(fits, sequences, scenario):
    ordinary = fits[scenario, 6, M_ORD]
    grouped = fits[scenario, 6, M_GROUP]
    keys = [key for key in ordinary if key[0] <= 5]
    assert len(keys) == 120 and all(key in grouped for key in keys)
    means = [sum(grouped[key][j]-ordinary[key][j] for key in keys)/len(keys)
             for j in range(2)]
    agree = sum(set(sequences[scenario, seed, M_ORD][:6])
                == set(sequences[scenario, seed, M_GROUP][:6])
                for seed in range(1, 6))
    return *means, agree


def fmt(value, digits=5):
    value = float(value)
    if abs(value) < 5e-14:
        return r'\(\simeq 0\)'
    if abs(value) < 0.5 * 10**(-digits):
        formatted = f'{value:.2e}'
        num, exp = formatted.split('e')
        return rf'\({num}\times 10^{{{int(exp)}}}\)'
    return f'{value:+.{digits}f}'


def write_main(old, new, target):
    datasets = {'1957': old, '49331': new}
    derived = {split: (means_by_fit(data['test_metrics']),
                       fit_sequences(data['selection']))
               for split, data in datasets.items()}
    lines = [r'\subsection{Sensitivity to trajectory splits and reduced dimension}',
             r'\label{sec:burgers-split-sensitivity}', '', r'''
Table~\ref{tab:burgers-splits} compares the first five fault-seed
IDs in the original and replication splits. For joint corruption
at \(r=6\), both scores retained the same final set in all five
realizations in split 1957, with a different order in each case.
In split 49331, the final sets differed in all five realizations.
The mean relative field error was \(0.16412\) with ordinary scoring
and \(0.33262\) with grouped scoring. The field and phase
differences had conditional 95\% crossed-bootstrap intervals of
\([0.12708,0.21126]\) and \([0.01876,0.04956]\) rad, respectively.
Both mean errors were higher under grouped scoring for each
individual joint fault seed in this split. At pool width \(m=16\),
preprocessing reduced the median missing projection energy of the
first four clean POD directions from \(19.17\%\) to \(0.24\%\) in
the joint condition. The two scoring rules subsequently selected
from the same preprocessed pool within each fit.''',
             r'''
\begin{table}[!tbp]
\centering
\small
\setlength{\tabcolsep}{5pt}
\caption{Cross-split comparison at \(r=6\) with shared preprocessing.
Differences are grouped minus ordinary scoring. Each row uses
fault-seed IDs 1--5 and 24 held-out trajectories per realization.
The final column counts realizations in which both scores retained
the same unordered set of directions.}
\label{tab:burgers-splits}
\begin{tabular}{@{}llrrr@{}}
\hline
Corruption & Split seed & Field difference & Phase difference (rad) & Same set \\
\hline''']
    for scenario in ('spatial', 'joint'):
        for name, (fits, sequences) in derived.items():
            field, phase, agree = main_values(fits, sequences, scenario)
            lines.append(f'{SCENARIOS[scenario]} & {name} & {fmt(field)} & '
                         f'{fmt(phase)} & {agree}/5 ' + r'\\')
    lines.append(r'''\hline
\end{tabular}
\end{table}

Under spatial corruption in split 49331, both scores selected
the same directions in all five realizations at \(r=3\).
At \(r=6\), their final sets differed in all five. The
mean field and phase errors were higher under grouped scoring
for each of these five realizations at \(r=6\). For both
spatial and joint corruption at this dimension, ordinary
scoring retained the third candidate-pool direction in every
replication fit, while grouped scoring omitted it in every fit.
Other directions also varied between the selected sets.
Supplementary Tables~S9 and S10 give the full dimension
comparison and the ordinary-score horizon ablation in split 49331.
''')
    target.write_text('\n'.join(lines))


def write_supplement(new, target):
    summary = {(v['comparison'], v['scenario'], int(v['r'])): v
               for v in new['paired_summary']}
    agreements = {(v['comparison'], v['scenario'], int(v['r'])): v
                  for v in new['selection_agreement']}
    lines = [r'''
\section{Held-out results for trajectory split 49331}
\label{sec:supp-trajectory-replication}

This replication independently regenerates the fitting, scoring,
calibration, and held-out trajectories. It uses shared preprocessing
and compares three scoring rules at \(r=3,6,9\). The 16 condition
and fault combinations comprise one clean fit and five realizations
per contaminated condition. Each fitted model is evaluated on 24
held-out trajectories. All 3,456 evaluations had finite field and
phase errors and there were no missing phases at eligible times.
All 32 fitting-side and scoring-side preprocessing solves met the
stopping tolerance.

The errors in Tables~\ref{tab:supp-dim-primary} and
\ref{tab:supp-dim-horizon} are paired within a trajectory split and
fault realization. Intervals describe uncertainty conditional on
this split, with crossed resampling over fault seeds and held-out
trajectories. The clean case has one fit and is reported descriptively.
A value of \(\simeq0\) denotes agreement to roundoff.
''']
    comparisons = [('primary_preprocessed', 'group_vs_ordinary', 'primary',
                    r'Grouped minus ordinary scoring at \(H=4\)'),
                   ('ordinary_forecast_ablation', 'ordinary_horizon', 'horizon',
                    r'Ordinary \(H=4\) minus ordinary \(H=0\)')]
    fields = ('Field', 'Phase')
    for tag, agreement, label, caption in comparisons:
        lines.append(r'''
\begin{table}[!htbp]
\centering
\footnotesize
\setlength{\tabcolsep}{3pt}
''' + rf'''\caption{{{caption} in split 49331. Brackets give conditional
95\% crossed-bootstrap intervals. Same set counts unordered final
direction-set agreement.}}
\label{{tab:supp-dim-{label}}}''' + r'''
\begin{tabular}{@{}llccc@{}}
\toprule
Corruption & \(r\) & Field difference & Phase difference (rad) & Same set \\
\midrule''')
        for scenario in SCENARIOS:
            for r in (3, 6, 9):
                v = summary[tag, scenario, r]
                a = agreements[agreement, scenario, r]
                values = []
                for field in fields:
                    point = fmt(v[f'mean{field}Difference'], 6)
                    if scenario != 'clean':
                        lo = float(v[field.lower()+'Lower95'])
                        hi = float(v[field.lower()+'Upper95'])
                        point = r'\shortstack[c]{' + point + r'\\' + f'{{[{lo:.6f}, {hi:.6f}]}}' + '}'
                    values.append(point)
                lines.append(f'{SCENARIOS[scenario]} & {r} & {values[0]} & {values[1]} & '
                             f"{a['nSameSet']}/{a['nExpected']} " + r'\\[2pt]')
        lines.append(r'''\bottomrule
\end{tabular}
\end{table}
''')
    target.write_text('\n'.join(lines))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('main_full', type=Path)
    parser.add_argument('replicate_49331', type=Path)
    parser.add_argument('target', type=Path)
    args = parser.parse_args()
    common = ('test_metrics', 'selection')
    original = read_rows(args.main_full, common)
    new = read_rows(args.replicate_49331, (*common, 'paired_summary', 'selection_agreement'))
    assert len(original['test_metrics']) == 12240
    assert len(new['test_metrics']) == 3456
    comparison = main_values(means_by_fit(new['test_metrics']), fit_sequences(new['selection']), 'joint')
    assert isclose(comparison[0], 0.16849992, abs_tol=5e-9) and comparison[2] == 0
    write_main(original, new, args.target/'burgers_split_results.tex')
    write_supplement(new, args.target/'split_supplement.tex')
