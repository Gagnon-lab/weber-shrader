import pandas as pd
from saving_loading import find_scenarios, load_all_scenarios, load_clone_names
from joblib import Parallel, delayed
from tqdm import tqdm
import argparse
import os
from itertools import islice
import traceback
import time
import warnings

import testis_model as tm
from testis_model.metrics import init_time, freq_at, run_likelihood, size

lm = tm.likelihood.LikelihoodModel(1000)


def run_likelihood_or_na(data):
    """Run the likelihood only when a drift rate is identifiable."""
    observed = data.loc[data['obs_result'].apply(lambda result: result[0] > 0)]

    # A clone absent throughout this window has no initial frequency, and one
    # observed time point contains no information about a drift rate.
    if observed['time'].nunique() < 2:
        return (pd.NA,) * 5

    return run_likelihood(data, lm=lm)


def process_clone(data):
    series = dict()
    it = init_time(data)
    if (data['obs_result'] == (0, 0)).any():
        return {
            'init_time': it if it is not None else pd.NA,
            'init_freq': freq_at(data, it) if it is not None else pd.NA,
            **dict.fromkeys(('r_opt', 'l_max', 'lower', 'upper', 'l_null', 'r_opt_e', 'r_opt_l'), pd.NA),
            'fit_status': 'Not fitted: sample with zero total observed counts',
        }
    if it is None:
        # There is no observed data from this clone.
        return None
    series['init_time'] = it
    series['init_freq'] = freq_at(data, series['init_time'])

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            category=RuntimeWarning,
            message=".*invalid value encountered in subtract.*"
        )
        r_opt, l_max, lower, upper, l_null = run_likelihood_or_na(data)

        data_early = data.query('time <= 12').copy()
        r_opt_e, _, _, _, _ = run_likelihood_or_na(data_early)

        data_late = data.query('time > 12').copy()
        r_opt_l, _, _, _, _ = run_likelihood_or_na(data_late)

    series['r_opt'] = r_opt
    series['l_max'] = l_max
    series['lower'] = lower
    series['upper'] = upper
    series['l_null'] = l_null
    
    series['r_opt_e'] = r_opt_e
    series['r_opt_l'] = r_opt_l

    return series

def process_scenario(scenario, n_sims, overwrite):    
    start_time = time.time()
    directory = os.path.join('.', 'scenarios', scenario)
    
    if n_sims is None:
        filename = os.path.join(directory, f'{scenario}_long.csv')
    else:
        filename = os.path.join(directory, f'{scenario}_long_test.csv')

    if not os.path.isdir(directory):
        return {'scenario': scenario, 'status': 'error - missing directory'}

    if os.path.exists(filename) and not overwrite:
        return {'scenario': scenario, 'status': 'skipped - file already exists'}

    fish_data, clone_data = load_all_scenarios(scenario)
    barcode_path = os.path.join(directory, 'barcodes.json')
    barcode_names = load_clone_names(scenario) if os.path.exists(barcode_path) else {}

    if n_sims is None:
        items = clone_data.items()
    else:
        items = islice(clone_data.items(), n_sims)
    
    all_series = []
    for (scenario, fish, duplicate, clone), data in items:
        try:    
            series = process_clone(data)
            if series is None:
                continue
            series['scenario'] = scenario
            series['fish'] = fish
            series['duplicate'] = duplicate
            series['clone'] = clone
            series['barcode'] = barcode_names.get((fish, clone), clone)
            
            all_series.append(series)
        except Exception as e:
            tb = traceback.format_exc()

            duration = time.time() - start_time
            return {'scenario': scenario, 'status': f'crash in fish {fish} clone {clone}, see traceback. Total runtime: {duration:.2f}s.', 'traceback': tb}
    
    df = pd.DataFrame(all_series)
    df.to_csv(filename, index = False)
    
    duration = time.time() - start_time
    return {'scenario': scenario, 'status': f'Success! Results saved to {filename}. Total runtime: {duration:.2f}s.'}

def main(min_idx, max_idx, n_sims, overwrite):
    print('Loading available scenarios...')
    scenarios = find_scenarios()
    print(f'There are {len(scenarios)} found scenarios: {scenarios}')
    max_idx = min(max_idx, len(scenarios))
    print(f'I will run scenarios[{min_idx}:{max_idx}].')

    scenarios_to_run = scenarios[min_idx:max_idx]

    results = Parallel(n_jobs=-1)(
        delayed(process_scenario)(s, n_sims, overwrite) for s in tqdm(scenarios_to_run, desc="Processing scenarios")
    )

    print('Finished running scenarios. Results are: ')
    for res in results:
        scenario = res['scenario']
        status = res['status']
        print(f'{scenario:<20}{status}')

        if 'traceback' in res:
            print(res['traceback'])
    

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Run long_metrics with optional scenarios.')
    
    parser.add_argument(
        '-s', '--scenarios',
        nargs = 2,
        type=int,
        metavar=('MIN_IDX', 'MAX_IDX'),
        help = 'Range of scenario names to run [min, max)'
    )
    
    parser.add_argument(
        '-o', '--overwrite',
        action = 'store_true',
        help = 'Overwrite existing outputs (default: False)'
    )

    parser.add_argument(
        '-n', '--nsims',
        type=int,
        default=None,
        help='Number of simulations to run (default: None)'
    )
    
    args = parser.parse_args()
    min_idx, max_idx = args.scenarios
    main(min_idx, max_idx, args.nsims, args.overwrite)
