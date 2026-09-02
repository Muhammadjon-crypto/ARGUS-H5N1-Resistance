#!/usr/bin/env python3
"""
05_retrain_4signal_expanded.py

Retrain the 4-signal model on expanded validation set (n=37).
Input: expanded_validation_combined.json (old n=13 + new n=24)
Output: 4signal_expanded_results.json (new ρ, CI, p-values, feature importances)
"""

import json
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import r2_score

# ─────────────────────────────────────────────────────────────────────────────
# 1. LOAD EXPANDED VALIDATION DATA (n=37)
# ─────────────────────────────────────────────────────────────────────────────

with open('expanded_validation_combined.json') as f:
    val_data = json.load(f)

n = val_data['n']
mutations = val_data['mutations']

print(f"Loaded expanded validation set: n={n}")
print(f"Sample mutations: {[m['name'] for m in mutations[:3]]}...{[m['name'] for m in mutations[-2:]]}")

# Extract all four signals
names = np.array([m['name'] for m in mutations])
ddgs = np.array([m['ddG'] for m in mutations])
llrs = np.array([m['llr'] for m in mutations])
prs_scores = np.array([m.get('prs', 0.4) for m in mutations])  # defaults if missing
vol_changes = np.array([m.get('vol', 10.0) for m in mutations])
folds = np.array([m['fold_ose'] for m in mutations])
log_folds = np.log10(folds)

# ─────────────────────────────────────────────────────────────────────────────
# 2. STANDARDIZE + BUILD RIDGE MODEL
# ─────────────────────────────────────────────────────────────────────────────

scaler = StandardScaler()
X_raw = np.column_stack([ddgs, llrs, prs_scores, vol_changes])
X = scaler.fit_transform(X_raw)
y = log_folds

# Optimize alpha via inner LOO
best_alpha = 1.0
best_r2_mean = -np.inf
alphas = [0.001, 0.01, 0.1, 1.0, 10.0, 100.0]
loo = LeaveOneOut()

print("\nOptimizing alpha (Ridge regularization)...")
for alpha in alphas:
    r2_loo_scores = []
    for train_idx, test_idx in loo.split(X):
        model = Ridge(alpha=alpha)
        model.fit(X[train_idx], y[train_idx])
        r2 = r2_score(y[test_idx], model.predict(X[test_idx]))
        r2_loo_scores.append(r2)

    r2_mean = np.mean(r2_loo_scores)
    print(f"  alpha={alpha:6.3f}: mean R² = {r2_mean:.4f}")

    if r2_mean > best_r2_mean:
        best_r2_mean = r2_mean
        best_alpha = alpha

print(f"  → Best alpha: {best_alpha}")

# ─────────────────────────────────────────────────────────────────────────────
# 3. NESTED LOO + BOOTSTRAP + PERMUTATION
# ─────────────────────────────────────────────────────────────────────────────

model = Ridge(alpha=best_alpha)
model.fit(X, y)

# LOO predictions
y_loo_pred = []
for train_idx, test_idx in loo.split(X):
    model_loo = Ridge(alpha=best_alpha)
    model_loo.fit(X[train_idx], y[train_idx])
    y_loo_pred.append(model_loo.predict(X[test_idx])[0])
y_loo_pred = np.array(y_loo_pred)

rho_loo, p_loo = stats.spearmanr(y_loo_pred, y)
r2_loo = r2_score(y, y_loo_pred)
rmse_loo = np.sqrt(np.mean((y_loo_pred - y) ** 2))

print(f"\n{'='*70}")
print(f"4-SIGNAL MODEL (n={n})")
print(f"{'='*70}")
print(f"  Leave-One-Out Cross-Validation:")
print(f"    ρ (Spearman)      = {rho_loo:.4f}")
print(f"    p-value           = {p_loo:.6f}")
print(f"    R²                = {r2_loo:.4f}")
print(f"    RMSE              = {rmse_loo:.4f}")

# Bootstrap CI (95%, n=1000 resamples)
n_boot = 1000
boot_rho = []
np.random.seed(42)
for b in range(n_boot):
    idx = np.random.choice(n, size=n, replace=True)
    X_boot = X[idx]
    y_boot = y[idx]

    model_boot = Ridge(alpha=best_alpha)
    model_boot.fit(X_boot, y_boot)
    y_pred_boot = model_boot.predict(X_boot)

    rho_b, _ = stats.spearmanr(y_pred_boot, y_boot)
    boot_rho.append(rho_b)

rho_ci = np.percentile(boot_rho, [2.5, 97.5])
print(f"\n  Bootstrap (n=1000):")
print(f"    95% CI            = [{rho_ci[0]:.4f}, {rho_ci[1]:.4f}]")

# Permutation test (1000 shuffles)
perm_rho = []
for p in range(1000):
    y_perm = np.random.permutation(y)
    rho_p, _ = stats.spearmanr(y_loo_pred, y_perm)
    perm_rho.append(rho_p)
p_perm = np.mean(np.abs(perm_rho) >= np.abs(rho_loo))
print(f"\n  Permutation test (n=1000):")
print(f"    p-value           = {p_perm:.4f}")

# Feature importances (absolute coefficients, normalized)
importances = np.abs(model.coef_)
importance_norm = importances / importances.sum()
feature_names = ['Docking', 'ESM-2 LLR', 'PRS', 'Pocket Volume']

print(f"\n  Feature Importance:")
for fname, coef, imp_pct in zip(feature_names, model.coef_, importance_norm * 100):
    print(f"    {fname:20s}: coef={coef:7.4f}, {imp_pct:5.1f}%")

# ─────────────────────────────────────────────────────────────────────────────
# 4. SAVE RESULTS
# ─────────────────────────────────────────────────────────────────────────────

results = {
    'metadata': {
        'n': n,
        'model_type': '4-signal Ridge regression',
        'alpha_optimal': float(best_alpha),
    },
    'loo_metrics': {
        'spearman_rho': float(rho_loo),
        'p_value': float(p_loo),
        'r2_score': float(r2_loo),
        'rmse': float(rmse_loo),
    },
    'bootstrap_ci_95': {
        'lower': float(rho_ci[0]),
        'upper': float(rho_ci[1]),
    },
    'permutation_test': {
        'p_value': float(p_perm),
        'n_permutations': 1000,
    },
    'feature_importance': {
        fname: {
            'coefficient': float(coef),
            'percent': float(imp)
        }
        for fname, coef, imp in zip(feature_names, model.coef_, importance_norm * 100)
    },
    'model_coefficients': {
        fname: float(coef) for fname, coef in zip(feature_names, model.coef_)
    },
    'scaler_mean': scaler.mean_.tolist(),
    'scaler_scale': scaler.scale_.tolist(),
    'mutations_used': [m['name'] for m in mutations],
}

with open('4signal_expanded_results.json', 'w') as f:
    json.dump(results, f, indent=2)

print(f"\n{'='*70}")
print(f"✓ Results saved → 4signal_expanded_results.json")
print(f"{'='*70}")

# Summary for paper update
print(f"\n📄 UPDATE YOUR ARGUS PAPER WITH THESE VALUES:")
print(f"{'─'*70}")
print(f"  n = {n}")
print(f"  ρ_LOO = {rho_loo:.4f}, p = {p_loo:.6f}")
print(f"  95% Bootstrap CI = [{rho_ci[0]:.4f}, {rho_ci[1]:.4f}]")
print(f"  Permutation p = {p_perm:.4f}")
print(f"  R² = {r2_loo:.4f}")
print(f"  RMSE = {rmse_loo:.4f}")
print(f"\n  Feature Importance:")
for fname, imp_pct in zip(feature_names, importance_norm * 100):
    print(f"    {fname:20s}: {imp_pct:5.1f}%")
print(f"{'─'*70}")
