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
    p.add_argument('--duration', required=True, choices=['1_ns','10_ns'])
    p.add_argument('--root', type=Path, default=Path('postprocessed'))
    p.add_argument('--mode', choices=['general','grouped','both'], default='both')
    p.add_argument('--group-size', type=positive, default=5, help='Total variants per group, including WT')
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
    args.root = args.root / args.duration
    run_dirs = sorted(d for d in args.root.iterdir() if (d / 'analysis').is_dir())
    wt_names = [d.name for d in run_dirs if re.fullmatch(r'WT(?:_\d+)?', d.name)]
    if not wt_names:
        raise ValueError('No WT runs found')
    wt = args.root / wt_names[0] / 'analysis'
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
    variants = {}
    for d in run_dirs:
        if d.name not in wt_names:
            variants.setdefault(re.sub(r'_\d+$', '', d.name), []).append(d.name)
    names = args.mutations or sorted(variants)
    names = list(dict.fromkeys(names))
    for name in names:
        if name not in variants:
            raise ValueError(f'Unknown variant: {name}')
    variants['WT'] = wt_names
    colors = {n: plt.get_cmap('turbo')(i/max(1,len(names)-1)) for i,n in enumerate(names)}

    jobs = []
    matched = set()
    for feature in features:
        if feature not in available:
            raise ValueError(f'Unknown WT feature: {feature}; use --list')
        last = None if feature == 'rmsfCA' else args.last_frames
        baseline = read_data(available[feature], last)
        metrics = [m for m in baseline.columns[1:] if not args.metric or m in args.metric]
        if not metrics:
            continue
        matched.update(metrics)
        tables = {}
        for name in ['WT'] + names:
            runs = []
            for run in variants[name]:
                path = args.root / run / 'analysis' / available[feature].name
                if not path.is_file():
                    raise ValueError(f'Missing file: {path}')
                data = read_data(path, last)
                if list(data.columns) != list(baseline.columns):
                    raise ValueError(f'{path}: headers do not match WT')
                if data.iloc[:,0].duplicated().any():
                    raise ValueError(f'{path}: duplicate x coordinates')
                runs.append(data.set_index(data.columns[0]))
            tables[name] = runs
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
        x = tables['WT'][0].index.name
        mutations = list(tables)[1:]
        # Shared limits make comparisons between panels meaningful.
        def draw(ax, members):
            for n in members:
                runs = tables[n]
                aligned = pd.concat([d[metric] for d in runs], axis=1, join='inner').sort_index()
                if aligned.empty:
                    raise ValueError(f'{n}: no common x coordinates across runs')
                mean = aligned.mean(axis=1)
                color = 'black' if n == 'WT' else colors[n]
                ax.plot(mean.index, mean, label=f'{n} (n={len(runs)})', color=color,
                        linewidth=2.2 if n=='WT' else 1.3, zorder=5 if n=='WT' else 2)
                if len(runs) > 1:
                    sd = aligned.std(axis=1)
                    ax.fill_between(mean.index.to_numpy(), (mean-sd).to_numpy(),
                                    (mean+sd).to_numpy(), color=color, alpha=.12)
            ax.set_xlabel(x)
            ax.set_ylabel(metric)
            ax.grid(alpha=.25)
        for mode in (['general','grouped'] if args.mode=='both' else [args.mode]):
            title = f'{args.duration} — {args.title or feature} — {metric}'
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
                stem = f'{args.duration}_{safe(feature)}_{safe(metric)}_{mode}'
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
