"""Experimental pipelines and generated simulation settings for sensitivity comparisons."""

experimental = 'full_pipeline'
non_spatial = 'r36_rp2_mimic'
experimental_scenarios = {
    experimental: 'Experimental data',
    'full_pipeline_TQ14': 'Exp. data (TQ 14)',
    'full_pipeline_MP0.95': 'Exp. data (MP 0.95)',
    'no_cluster': 'Exp. data (no cluster)',
    'full_pipeline_trunc': 'Truncated barcodes',
    'no_anomaly_detect': 'No anomaly detection',
}
simulation_scenarios = {
    non_spatial: 'Non-spatial (rp=2)',
}
for rate in [36, 72]:
    for c1 in [0.25, 0.75, 0.95]:
        for c2 in [0.25, 0.75, 0.95]:
            scenario = f'r{rate}_rp{rate}_c1-{c1}_c2-{c2}_space'
            simulation_scenarios[scenario] = f'Spatial (r={rate}, rp={rate})\nc1={c1}, c2={c2}'
for kq in [0.05, 0.1, 0.3]:
    for ka in [0, 0.05, 0.1, 0.3]:
        simulation_scenarios[f'r36_rp2_kq{kq}_ka{ka}_mimic'] = f'Quiescent (rp=2)\nkq={kq}, ka={ka}'

comparisons = [('Main', experimental, non_spatial)]
comparisons += [('Pipeline', dataset, non_spatial) for dataset in experimental_scenarios if dataset != experimental]
comparisons += [('Model', experimental, sim) for sim in simulation_scenarios if sim != non_spatial]
