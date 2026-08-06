"""
05_calibrated_argus_score.py
Weight optimization + isotonic calibration for the ARGUS score.
Saves saturation_argus_scored.json with argus_score per mutation.
"""
import json, os, numpy as np
from sklearn.isotonic import IsotonicRegression
from sklearn.preprocessing import MinMaxScaler
from sklearn.model_selection import LeaveOneOut
from scipy import stats

BASE        = os.path.expanduser('~/H5N1_local')
RESULTS_DIR = f'{BASE}/results'

VALIDATION = [
    {'name':'E119A','ddG':0.385, 'llr':-0.0291,'fold':35,    'subtype':'H5N1'},
    {'name':'E119V','ddG':0.372, 'llr':-0.2144,'fold':500,   'subtype':'H1N1pdm09'},
    {'name':'R292K','ddG':0.326, 'llr':-9.2571,'fold':100000,'subtype':'H1N1pdm09'},
    {'name':'I223R','ddG':0.303, 'llr':-8.0257,'fold':8.9,   'subtype':'H1N1pdm09'},
    {'name':'N294S','ddG':0.120, 'llr':-9.9964,'fold':30,    'subtype':'H5N1'},
    {'name':'K150N','ddG':0.126, 'llr': 0.1865,'fold':1,     'subtype':'H5N1'},
    {'name':'I222M','ddG':-0.319,'llr':-1.2655,'fold':8,     'subtype':'H5N1'},
    {'name':'I222V','ddG':0.027, 'llr':-0.6880,'fold':2.5,   'subtype':'H5N1'},
]

ddgs      = np.array([r['ddG'] for r in VALIDATION])
llrs      = np.array([r['llr'] for r in VALIDATION])
log_folds = np.log10([r['fold'] for r in VALIDATION])

scaler_ddg = MinMaxScaler().fit(ddgs.reshape(-1,1))
scaler_llr = MinMaxScaler().fit((-llrs).reshape(-1,1))

best_rho, best_w = -999, 0.9
for w in np.arange(0,1.01,0.05):
    raw = w*scaler_ddg.transform(ddgs.reshape(-1,1)).flatten() + \
          (1-w)*scaler_llr.transform((-llrs).reshape(-1,1)).flatten()
    rho,_ = stats.spearmanr(raw, log_folds)
    if rho > best_rho: best_rho, best_w = rho, w

print(f"Optimal weight: {best_w:.2f} docking + {1-best_w:.2f} ESM-2")
print(f"In-sample Spearman rho = {best_rho:.3f}")

raw_val = best_w*scaler_ddg.transform(ddgs.reshape(-1,1)).flatten() + \
          (1-best_w)*scaler_llr.transform((-llrs).reshape(-1,1)).flatten()

loo = LeaveOneOut()
loo_preds, loo_true = [], []
for tr,te in loo.split(raw_val):
    iso = IsotonicRegression(out_of_bounds='clip')
    iso.fit(raw_val[tr], (log_folds/log_folds.max())[tr])
    loo_preds.append(iso.predict(raw_val[te])[0])
    loo_true.append((log_folds/log_folds.max())[te][0])
loo_rho, loo_p = stats.spearmanr(loo_preds, loo_true)
print(f"LOO rho = {loo_rho:.3f}, p = {loo_p:.3f}")

with open(f'{RESULTS_DIR}/saturation_mutagenesis.json') as f:
    sat = json.load(f)
sat_c = [r for r in sat if 'ddG_kcal_mol' in r]

sat_ddg_n = scaler_ddg.transform(np.clip([r['ddG_kcal_mol'] for r in sat_c],
                                          ddgs.min(),ddgs.max()).reshape(-1,1)).flatten()
sat_llr_n = scaler_llr.transform(np.clip([-r['esm_llr'] for r in sat_c],
                                          (-llrs).min(),(-llrs).max()).reshape(-1,1)).flatten()
sat_raw = best_w*sat_ddg_n + (1-best_w)*sat_llr_n

for i,r in enumerate(sat_c):
    r['argus_score'] = float(sat_raw[i])
sat_c.sort(key=lambda r: -r['argus_score'])

out = f'{RESULTS_DIR}/saturation_argus_scored.json'
with open(out,'w') as f: json.dump(sat_c,f,indent=2)
print(f"Top 5: {[r['mutation'] for r in sat_c[:5]]}")
print(f"Saved to {out}")
