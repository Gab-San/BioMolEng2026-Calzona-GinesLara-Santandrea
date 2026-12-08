#!/usr/bin/env python3
"""Plot analysisMD metrics for WT alone or against mutants, with optional replica averaging and duration selection."""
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


def probability(value):
    x = float(value)
    if not (0.0 <= x <= 1.0):
        raise argparse.ArgumentTypeError('Expected a value between 0 and 1')
    return x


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


def smooth_series(series, window):
    if window is None or window <= 1:
        return series
    return series.rolling(window=window, center=True, min_periods=1).mean()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('features', nargs='*', help='Analysis filenames without .dat, or all')
    p.add_argument('--duration', choices=['1_ns','10_ns'])
    p.add_argument('--root', type=Path, default=Path('postprocessed'))
    p.add_argument('--mode', choices=['general','grouped','both'], default='both')
    p.add_argument('--group-size', type=positive, default=5, help='Total variants per group, including WT')
    p.add_argument('--columns', type=positive, default=2, help='Subplot grid columns')
    p.add_argument('--last-frames', type=positive)
    p.add_argument('--metric', action='append', help='Exact dependent-column header; repeat to select multiple')
    p.add_argument('--list', action='store_true', help='List available WT features and headers')
    p.add_argument('--mutations', nargs='+', help='Mutation directories in desired order (WT automatic)')
    p.add_argument('--wt-only', action='store_true', help='Plot WT and its replicas only')
    p.add_argument('--wt-replicas', choices=['mean','individual','both'], default='mean', help='WT display: mean ± sample SD, individual replicas, or both')
    p.add_argument('--replicas', choices=['auto','mean','individual'], default='auto', help='Mutant grouping: auto averages with --duration, otherwise separate runs')
    p.add_argument('--smooth', type=positive, help='Centered moving-average window for display only')
    p.add_argument('--replica-alpha', type=probability, default=0.12, help='Transparency for background replica traces')
    p.add_argument('--band-alpha', type=probability, default=0.10, help='Transparency for ±SD band around the mean')
    p.add_argument('--title', help='Custom figure title prefix')
    p.add_argument('-o','--output', type=Path, help='Output directory; otherwise show figures')
    p.add_argument('--format', choices=['png','pdf','svg'], default='png')
    p.add_argument('--dpi', type=positive, default=300)
    args = p.parse_args()
    if args.wt_only and args.mutations:
        p.error('--wt-only and --mutations cannot be combined')
    if args.group_size < 2 and not args.wt_only:
        p.error('--group-size must include WT and at least one mutation')
    if args.duration:
        args.root = args.root / args.duration
    average_mutants = args.replicas == 'mean' or (args.replicas == 'auto' and args.duration is not None)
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
            key = re.sub(r'_\d+$', '', d.name) if average_mutants else d.name
            variants.setdefault(key, []).append(d.name)
    names = [] if args.wt_only else (args.mutations or sorted(variants))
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
            run_labels = []
            for run in variants[name]:
                path = args.root / run / 'analysis' / available[feature].name
                if not path.is_file():
                    if args.duration or name == 'WT':
                        raise ValueError(f'Missing file: {path}')
                    print(f'Skipping missing file: {path}')
                    continue
                data = read_data(path, last)
                if list(data.columns) != list(baseline.columns):
                    raise ValueError(f'{path}: headers do not match WT')
                if data.iloc[:,0].duplicated().any():
                    raise ValueError(f'{path}: duplicate x coordinates')
                runs.append(data.set_index(data.columns[0]))
                run_labels.append(run)
            if runs:
                tables[name] = list(zip(run_labels, runs))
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
        x = tables['WT'][0][1].index.name
        mutations = list(tables)[1:]

        def draw_group(ax, n, wt_mode=False):
            runs = tables[n]
            if n == 'WT' and args.wt_replicas in ('individual', 'both'):
                for _, d in runs:
                    y = smooth_series(d[metric], args.smooth)
                    ax.plot(d.index, y, color='0.65', linewidth=0.8,
                            alpha=args.replica_alpha, zorder=1,
                            marker='o' if len(d)==1 else None)
                if args.wt_replicas == 'individual':
                    return

            aligned = pd.concat([d[metric] for _, d in runs], axis=1, join='inner').sort_index()
            if aligned.empty:
                raise ValueError(f'{n}: no common x coordinates across runs')
            smoothed = aligned.apply(lambda s: smooth_series(s, args.smooth), axis=0)
            mean = smoothed.mean(axis=1)
            color = 'black' if n == 'WT' else colors[n]
            label = f'{n} (n={len(runs)})'
            line_width = 3.0 if n == 'WT' else 1.8
            z = 5 if n == 'WT' else 3
            ax.plot(mean.index, mean, label=label, color=color,
                    linewidth=line_width, zorder=z,
                    marker='o' if len(mean)==1 else None)
            if len(runs) > 1 and args.band_alpha > 0:
                sd = smoothed.std(axis=1)
                ax.fill_between(mean.index.to_numpy(), (mean-sd).to_numpy(),
                                (mean+sd).to_numpy(), color=color,
                                alpha=args.band_alpha, zorder=z-1)

        def draw(ax, members):
            for n in members:
                draw_group(ax, n, wt_mode=(n == 'WT'))
            ax.set_xlabel(x)
            ax.set_ylabel(metric)
            ax.grid(alpha=.25)

        modes = ['wt'] if args.wt_only else (['general','grouped'] if args.mode=='both' else [args.mode])
        for mode in modes:
            prefix = f'{args.duration} — ' if args.duration else ''
            title = f'{prefix}{args.title or feature} — {metric}'
            if mode in ('general', 'wt'):
                fig, ax = plt.subplots(figsize=(11,6), layout='constrained')
                draw(ax, list(tables))
                ax.legend(loc='upper left', bbox_to_anchor=(1.01,1), fontsize=8, ncol=max(1,math.ceil(len(tables)/24)))
                extra = ' — wild type' if mode == 'wt' else ' — mutation comparison'
                if args.smooth and args.smooth > 1:
                    extra += f' — smoothed ({args.smooth}-point window)'
                ax.set_title(title + extra)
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
                sup = title + ' — grouped comparison'
                if args.smooth and args.smooth > 1:
                    sup += f' — smoothed ({args.smooth}-point window)'
                fig.suptitle(sup)
            if args.output:
                prefix = f'{args.duration}_' if args.duration else ''
                suffix = f'wt_{args.wt_replicas}' if mode == 'wt' else mode
                if args.smooth and args.smooth > 1:
                    suffix += f'_smooth_{args.smooth}'
                stem = f'{prefix}{safe(feature)}_{safe(metric)}_{suffix}'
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
