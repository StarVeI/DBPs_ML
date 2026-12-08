"""Verify saved R1 result tables and, on request, run a real inference smoke test."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median
from time import perf_counter


ROOT = Path(__file__).resolve().parents[1]
LOCKED_DATA_SHA256 = {
    # RELEASE_DATA_CHECKSUMS
    'endpoint_dictionary.csv': 'a9942eba9dcb0f7e51eccd548ad2a8159f47d7bde1bc41c86b8f17d70f6c5837',
    'Fig4_Strategy_C310_All27.csv': 'ef58673c11d32014672cc0b24db38209bfb4b6688910e4b9bdbd52e33af36205',
    'Fig5_Treatment_Summary/Fig5_Observed_Property_Directions.csv': '48d7fe032d890c9be3fe6e0456bd8b814f9e4390a78020c1a3719c288abfd527',
    'Fig5_Treatment_Summary/Fig5_Property_Support.csv': 'aae2451085770aaf9c62ab48c203516be3acb46fe97d96eed996cd9debb1b042',
    'Fig5_Treatment_Summary/Fig5d_All72_L02_Age_EBCT.csv': '8f8c67ec5fa55be44967190ca9fcd817053061163e2a66f859dabada48eec3c8',
    'Fig5_Treatment_Summary/Metrics.csv': '4517a9f550cf3eeec39495c7b72b056c06bcad5b1a92a85ec0ad17e5e3d9f7e8',
    'Fig5_Treatment_Summary/Same_Target_Curves_All210.csv': '41a574e16f92e89f909bc0f01b06016ca1791dd35c29bc3c6a26b2c850d47cbe',
    'Fig5_Treatment_Summary/Table_S148a_GB_Three_Settings.csv': '0627e01f1acf18f074b5b04a2a8573dfb6d151583147123ceb231b3241810e67',
    'Treatment_Demo_Responses.csv': '867b9b0e87006da89cee495f8199933b9f1ea46e91bbc1001bd99e585d0d897a',
    'Treatment_Demo_Scenarios.csv': '9d8d8205bc5cc74ce0dae0fbae193b0db088788e5eaba1cfd7266f2bb42fc9d0',
    'Treatment_Rules.csv': 'a0d169ce48e7343560112891727dfe48aead51a8f4d3c9e3ebad6e800b3a8acb',
    'Validation_120k_Anonymized.csv': 'b00d8d142ec35e9f86f77bd3dda7c7d14824b3d49349bf7abc418916ed6380a8',
}


def require(test, explanation):
    if not test:
        raise ValueError(explanation)


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def read(name):
    with (ROOT/'data'/name).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def verify_validation():
    rows = read('Validation_120k_Anonymized.csv')
    require(len(rows) == 8, 'Expected eight scenario-and-policy summary rows')
    summaries = {}
    for policy in ('zero', 'half'):
        group = [r for r in rows if r['lod_policy'] == policy]
        require([r['scenario'] for r in group] == ['S1','S2','S3','S4'], f'Unexpected regime order for {policy}')
        require(all(int(r['n']) == 2 for r in group), f'Unexpected paired-run count for {policy}')
        for row in group:
            for key in ('b','t'):
                mean = float(row[f'{key}_mean'])
                lo,hi = float(row[f'{key}_min']),float(row[f'{key}_max'])
                require(lo <= mean <= hi, f'Invalid mean or range for {row["scenario"]} / {key}')
                expect = 100 * mean / float(group[0][f'{key}_mean'])
                require(math.isclose(expect, float(row[f'{key}_rel_pct']), abs_tol=1e-7),
                        f'Relative mean mismatch for {row["scenario"]} / {key}')
        summaries[policy] = [{ 'scenario':r['scenario'], 'B13_pct':round(float(r['b_rel_pct']),4),
                               'T13_pct':round(float(r['t_rel_pct']),4)} for r in group]
    check = summaries['zero'][2]
    require(round(100-check['B13_pct'],1)==65.6 and round(100-check['T13_pct'],1)==82.9,
            'S3 does not reproduce the locked primary burden and cytotoxicity reductions')
    return summaries


def verify_saved_results():
    observed={p.relative_to(ROOT/'data').as_posix() for p in (ROOT/'data').rglob('*.csv')}
    require(bool(LOCKED_DATA_SHA256) and observed==set(LOCKED_DATA_SHA256), 'Release CSV allowlist mismatch')
    for name,wanted in LOCKED_DATA_SHA256.items():
        require(digest(ROOT/'data'/name)==wanted, f'Saved data failed checksum verification: {name}')
    endpoints=read('endpoint_dictionary.csv')
    require(len(endpoints)==20 and len({r['endpoint_id'] for r in endpoints})==20,'Expected 20 unique endpoints')
    figure4=read('Fig4_Strategy_C310_All27.csv')
    contact=read('Fig5_Treatment_Summary/Fig5d_All72_L02_Age_EBCT.csv')
    curves=read('Fig5_Treatment_Summary/Same_Target_Curves_All210.csv')
    require(len(figure4)==27 and len(contact)==72 and len(curves)==210,'Unexpected saved comparison table row count')
    fig4_checks=0
    for r in figure4:
        for kind in ('b','t'):
            base=float(r['uniform_'+kind])
            require(base>0,'Fig. 4 uniform baseline must be positive')
            expect=100*(1-float(r[kind+'_absolute'])/base)
            require(math.isclose(expect,float(r[kind+'_gain_pct']),abs_tol=1e-7),'Fig. 4 strategy gain failed arithmetic verification')
            fig4_checks+=1
    fig_selection=[r for r in contact if r['selected_for_figure'].casefold() in {'1','true','yes'}]
    require(len(fig_selection)==24 and {float(r['ebct_min']) for r in fig_selection}=={5,10,15}, 'Fig. 5d selector mismatch')
    bac={(r['compound'],float(r['ebct_min'])):float(r['removal_pct']) for r in fig_selection}
    plotted_deltas=[median(bac[(c,b)]-bac[(c,a)] for c,t in bac if t==a) for a,b in ((5,10),(10,15))]
    all_bac={(r['compound'],r['media_age_years'],float(r['ebct_min'])):float(r['removal_pct']) for r in contact}
    operating_deltas=[median(all_bac[(c,age,b)]-all_bac[(c,age,a)] for c,age,t in all_bac if t==a)
                      for a,b in ((5,10),(10,15))]
    require([round(x,2) for x in plotted_deltas]==[17.8,13.35], 'Fig. 5d plotted BAC points failed verification')
    require([round(x,1) for x in operating_deltas]==[18.0,13.5], 'BAC changes across the three bed ages disagree with S147')
    performance=read('Fig5_Treatment_Summary/Metrics.csv')
    require(len(performance)==7 and len({r['family'] for r in performance})==7, 'Expected one model-reporting row per family')
    for r in performance:
        reduction=100*(1-float(r['group_mae'])/float(r['op_group_mae']))
        require(math.isclose(reduction,float(r['mae_reduction_pct']),abs_tol=1e-8), 'Model MAE reduction failed arithmetic verification')
        require(math.isclose(float(r['r2'])-float(r['op_r2']),float(r['r2_change']),abs_tol=1e-8), 'Model score difference failed arithmetic verification')
    for c in curves:
        u,s=float(c['uniform_carbon']),float(c['removed_carbon'])
        require(u>0 and s>=0, 'Invalid carbon requirement on saved curve')
        pct=float(c['carbon_saving_pct'])
        require(math.isclose(pct,100*(1-s/u),abs_tol=.003), 'Saved curve carbon savings failed arithmetic verification')
    model_manifest=json.loads((ROOT/'models/model_manifest.json').read_text(encoding='utf-8'))
    records=[r for e in model_manifest['endpoints'].values() for r in e['models'].values()]
    require(len(records)==40, 'Expected both seed-42 routes for 20 endpoints')
    for r in records:
        path=(ROOT/'models'/r['file']).resolve()
        require(path.is_relative_to(ROOT/'models') and digest(path)==r['sha256'], f'Model SHA-256 mismatch: {path.name}')
    return {'mode':'verify saved results','csv_checksums':len(observed),'frozen_weight_checksums':len(records),
            'figure_4_strategy_rows':len(figure4),'figure_4_paired_arithmetic_checks':fig4_checks,
            'figure_5d_saved_rows':len(contact),'figure_5d_plot_rows':len(fig_selection),
            'figure_5d_median_increments_pp':[round(x,2) for x in plotted_deltas],
            's147_all_bed_age_median_increments_pp':[round(x,1) for x in operating_deltas],
            'seven_family_model_rows_verified':len(performance),
            'protection_curve_rows':len(curves),'endpoints':len(endpoints),'validation_table':verify_validation(),
            'fits':0,'inference_calls':0,'optimization_calls':0}


def run_inference():
    from formation_predict import FormationBank
    bank=FormationBank()
    conditions={'precursor_mg_l':5,'ph':7,'time_h':24}
    tests={'Oc1ccccc1':'Tweedie','CCCCCCCCCCCCCCCCCCC(=O)O':'Extra Trees'}
    predictions=[]
    for smiles,route in tests.items():
        r=bank.predict_smiles(smiles,'chlorine',conditions,endpoints=['TCM'])['predictions'][0]
        require(r['branch']==route and math.isfinite(r['raw_mol_per_mol']), f'Inference smoke test failed for {route}')
        predictions.append(r)
    return {'mode':'actual frozen inference','fits':0,'inference_calls':len(predictions),'predictions':predictions}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--smoke-inference',action='store_true',help='Run actual Tweedie and Extra Trees predictions after table verification')
    args=parser.parse_args()
    start=perf_counter()
    result=verify_saved_results()
    result['verified_seconds']=round(perf_counter()-start,3)
    print(json.dumps(result,indent=2))
    if args.smoke_inference:
        print(json.dumps(run_inference(),indent=2))


if __name__=='__main__':
    main()
