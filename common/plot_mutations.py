#!/usr/bin/env python3
"""Plot analysisMD metrics against WT, with optional grouped subplots."""
import argparse
import math
import re
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def positive(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError('Expected a positive integer')
    return n


def read_data(path, last_frames):
    data = pd.read_csv(path, sep='\t', comment='#', encoding='utf-8')
    if data.empty or data.shape[1] < 2:
        raise ValueError(f'{path}: expected a header and at least two columns')
    data = data.apply(pd.to_numeric, errors='raise')
    if not np.isfinite(data.to_numpy(dtype=float)).all():
        raise ValueError(f'{path}: non-finite data')
    if last_frames is not None:
        if len(data) < last_frames:
            raise ValueError(f'{path}: only {len(data)} rows; requested {last_frames}')
        data = data.tail(last_frames)
        print(f'{path}: selected {len(data)} rows, {data.iloc[0,0]:g} to {data.iloc[-1,0]:g}')
    return data


def safe(s):
    return re.sub(r'[^\w.-]+', '_', s).strip('_.') or 'metric'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('features', nargs='*', help='Analysis filenames without .dat, or all')
    p.add_argument('--root', type=Path, default=Path('postprocessed'))
    p.add_argument('--mode', choices=['general','grouped','both'], default='both')
    p.add_argument('--group-size', type=positive, default=5, help='Total curves per group, including WT')
    p.add_argument('--columns', type=positive, default=2, help='Subplot grid columns')
    p.add_argument('--last-frames', type=positive)
    p.add_argument('--metric', action='append', help='Exact dependent-column header; repeat to select multiple')
    p.add_argument('--list', action='store_true', help='List available WT features and headers')
    p.add_argument('--mutations', nargs='+', help='Mutation directories in desired order (WT automatic)')
    p.add_argument('--title', help='Custom figure title prefix')
    p.add_argument('-o','--output', type=Path, help='Output directory; otherwise show figures')
    p.add_argument('--format', choices=['png','pdf','svg'], default='png')
    p.add_argument('--dpi', type=positive, default=300)
    args = p.parse_args()
    if args.group_size < 2:
        p.error('--group-size must include WT and at least one mutation')
    wt = args.root / 'WT' / 'analysis'
    available = {f.stem:f for f in sorted(wt.glob('*.dat'))}
    if not available:
        raise ValueError(f'No WT .dat files in {wt}')
    if args.list:
        for name, path in available.items():
            print(f'{name}: {", ".join(pd.read_csv(path, sep=chr(9), comment="#", nrows=0).columns[1:])}')
        return
    if not args.features:
        p.error('Choose a feature, all, or --list')
    features = list(available) if args.features == ['all'] else list(dict.fromkeys(Path(s).stem for s in args.features))
    names = args.mutations if args.mutations else sorted(d.name for d in args.root.iterdir() if d.is_dir() and d.name != 'WT')
    names = list(dict.fromkeys(n for n in names if n != 'WT'))
    for name in names:
        if not (args.root / name).is_dir():
            raise ValueError(f'Unknown mutation: {name}')
    colors = {n: plt.get_cmap('turbo')(i/max(1,len(names)-1)) for i,n in enumerate(names)}
    styles = ['-', '--', '-.', ':']
    jobs = []
    matched = set()
    for feature in features:
        if feature not in available:
            raise ValueError(f'Unknown WT feature: {feature}; use --list')
        baseline = read_data(available[feature], args.last_frames)
        metrics = [m for m in baseline.columns[1:] if not args.metric or m in args.metric]
        if not metrics:
            continue
        matched.update(metrics)
        tables = {'WT': baseline}
        for name in names:
            path = args.root / name / 'analysis' / available[feature].name
            if not path.is_file():
                print(f'Skipping missing file: {path}')
                continue
            data = read_data(path, args.last_frames)
            if list(data.columns) != list(baseline.columns):
                raise ValueError(f'{path}: headers do not match WT')
            tables[name] = data
        for metric in metrics:
            jobs.append((feature,metric,tables))
    if args.metric and set(args.metric)-matched:
        raise ValueError(f'Unknown metric headers: {set(args.metric)-matched}; use --list')
    if not jobs:
        raise ValueError('No matching metrics')
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
    used = set()
    for feature, metric, tables in jobs:
        x = tables['WT'].columns[0]
        mutations = list(tables)[1:]
        # Shared limits make comparisons between panels meaningful.
        def draw(ax, members):
            for n in members:
                d = tables[n]
                ax.plot(d[x], d[metric], label=n, color='black' if n=='WT' else colors[n],
                        linewidth=2.2 if n=='WT' else 1.3, linestyle='-' if n=='WT' else styles[names.index(n)%len(styles)],
                        zorder=5 if n=='WT' else 2, marker='o' if len(d)==1 else None)
            ax.set_xlabel(x)
            ax.set_ylabel(metric)
            ax.grid(alpha=.25)
        for mode in (['general','grouped'] if args.mode=='both' else [args.mode]):
            title = f'{args.title or feature} — {metric}'
            if mode == 'general':
                fig, ax = plt.subplots(figsize=(11,6), layout='constrained')
                draw(ax, list(tables))
                ax.legend(loc='upper left', bbox_to_anchor=(1.01,1), fontsize=8, ncol=max(1,math.ceil(len(tables)/24)))
                ax.set_title(title + ' — all mutations')
            else:
                step = args.group_size-1
                groups = [mutations[i:i+step] for i in range(0,len(mutations),step)] or [[]]
                cols = min(args.columns,len(groups))
                rows = math.ceil(len(groups)/cols)
                fig, axes = plt.subplots(rows,cols,figsize=(6*cols,3.8*rows),sharex=True,sharey=True,squeeze=False,layout='constrained')
                for i,(ax,group) in enumerate(zip(axes.flat,groups),1):
                    draw(ax,['WT']+group)
                    ax.set_title(f'Group {i}')
                    ax.legend(fontsize=8)
                    ax.tick_params(labelbottom=True,labelleft=True)
                    print(f'{feature} / {metric} / group {i}: WT, '+', '.join(group))
                for ax in list(axes.flat)[len(groups):]:
                    ax.set_visible(False)
                fig.suptitle(title + ' — grouped comparison')
            if args.output:
                stem = f'{safe(feature)}_{safe(metric)}_{mode}'
                path = args.output / f'{stem}.{args.format}'
                i=2
                while path in used:
                    path=args.output / f'{stem}_{i}.{args.format}'
                    i+=1
                used.add(path)
                fig.savefig(path,dpi=args.dpi,bbox_inches='tight')
                print(f'Saved: {path}')
                plt.close(fig)
            else:
                plt.show()
                plt.close(fig)


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError) as exc:
        raise SystemExit(f'Error: {exc}')
