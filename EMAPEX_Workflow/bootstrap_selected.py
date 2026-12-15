"""Run the inherited first-pass event analysis for every float and launch pair."""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

import pandas as pd

from cohorts import FLOATS, PAIRS, SINGLETONS, group_name
from run_pipeline import process, wind_rows, wind_analysis

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw-dir', type=Path, required=True)
    parser.add_argument('--wind-match', type=Path, required=True,
                        help='Existing profile-matched wind CSV with tauEast24h/tauNorth24h')
    parser.add_argument('--output-dir', type=Path, default=ROOT/'output'/'bootstrap')
    parser.add_argument('--iterations', type=int, default=2000)
    args = parser.parse_args()
    input_dir = args.output_dir/'analysis_input'
    input_dir.mkdir(parents=True, exist_ok=True)

    parts = []
    for float_id in FLOATS:
        path = args.raw_dir/(float_id+'.nc')
        if not path.is_file():
            raise FileNotFoundError(path)
        dataset = process(path)
        parts.append(wind_rows(dataset))
        dataset.to_netcdf(input_dir/(float_id+'_processed.nc'))
        print(f'Processed {float_id}', flush=True)
    positions = pd.concat(parts, ignore_index=True)
    positions.to_csv(input_dir/'emapex_wind_inputs.csv', index=False)

    matched = pd.read_csv(args.wind_match)
    matched = matched.set_index(['floatId', 'profileIndex']).loc[
        pd.MultiIndex.from_frame(positions[['floatId', 'profileIndex']])
    ].reset_index()
    matched.to_csv(input_dir/'emapex_era5_wind_matched.csv', index=False)
    wind_analysis(input_dir/'emapex_era5_wind_matched.csv', positions, input_dir)
    events = pd.read_csv(input_dir/'emapex_wind_events_first_pass.csv')
    events.to_csv(args.output_dir/'all_candidate_events.csv', index=False)

    groups = [('pair', pair) for pair in PAIRS]
    groups += [('single' if fid in SINGLETONS else 'float', (fid,)) for fid in FLOATS]
    inventory = []
    for kind, ids in groups:
        name = group_name(ids)
        count = int(events.floatId.isin(ids).sum())
        result_dir = args.output_dir/('pairs' if kind == 'pair' else 'floats')/name/'results'
        if count == 0:
            inventory.append(dict(groupType=kind, group=name, candidateFloatEvents=0,
                                  temporalClusters=0, status='no candidate events'))
            continue
        command = [sys.executable, str(ROOT/'bootstrap_events.py'), '--input', str(input_dir),
                   '--output', str(result_dir), '--iterations', str(args.iterations),
                   '--min-clusters', '2', '--float-ids', *ids]
        subprocess.run(command, check=True)
        membership = pd.read_csv(result_dir/'candidate_cluster_membership.csv')
        inventory.append(dict(groupType=kind, group=name, candidateFloatEvents=count,
                              temporalClusters=membership.cluster.nunique(), status='complete'))
    pd.DataFrame(inventory).to_csv(args.output_dir/'event_inventory.csv', index=False)
    print(f'Wrote {len(events)} candidate float events across {len(FLOATS)} floats.')


if __name__ == '__main__':
    main()
