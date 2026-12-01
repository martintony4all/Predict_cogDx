#!/usr/bin/env python3
"""
    FULL = non-DER + observed DERs | REDUCED = non-DER only | IMPUTED = non-DER + DERs reconstructed after masking all DERs

Evidence tiers:
  TIER 1  PRIMARY, strict source-only (S0).  Nothing from any evaluation cohort is used for any learned step.
  TIER 2  PRESPECIFIED SOURCE-ONLY SHIFT-ROBUSTNESS (S1-S3).  Fitted on development data only; every strategy is
          reported; none is chosen by external performance.
              S1 winsorize to development 1-99th percentiles   S2 S1 + DERs residualised on covariates (cross-fitted)
              S3 S1 + Age dropped
          + source-only temperature calibration (fit on development out-of-fold predictions).
  TIER 3  TRANSDUCTIVE / UNSUPERVISED DOMAIN ADAPTATION (T1-T3).  Uses the UNLABELED features of the evaluation cohort
          at inference, so it is NOT independent validation.  Labelled TRANSDUCTIVE_NOT_INDEPENDENT.
              T1 DER quantile-mapping to development   T2 non-clinical continuous quantile-mapping   T3 EM prior-shift
  DIAGNOSTICS  ASMD, domain-classifier AUC, class-prior shift, DER provenance (PMM signature), performance by Age
          range, calibration (ECE/Brier), leave-development-cohort-out (if COHORT_COL).
"""
import os, sys, json, shutil, zipfile, warnings, platform, re, datetime
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Optional
import numpy as np, pandas as pd, joblib
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import binom, spearmanr, chi2_contingency
from scipy.optimize import minimize_scalar
from sklearn.experimental import enable_iterative_imputer  # noqa
from sklearn.impute import IterativeImputer, SimpleImputer
from sklearn.linear_model import BayesianRidge, RidgeCV, LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import mutual_info_classif
from sklearn.model_selection import StratifiedKFold, KFold, LeaveOneGroupOut, train_test_split, cross_val_predict
from sklearn.neighbors import NearestNeighbors
from sklearn.pipeline import make_pipeline
from sklearn.metrics import (accuracy_score, balanced_accuracy_score, f1_score, roc_auc_score, log_loss,
                             mean_absolute_error, mean_squared_error, r2_score)
warnings.filterwarnings("ignore")
try: from imblearn.over_sampling import SMOTE
except Exception: SMOTE = None

CLS = np.array([1, 2, 3, 4]); CLS_NAMES = {1: "NCI", 2: "MCI", 3: "AD", 4: "OTHER_DEMENTIA"}
FINAL_CLASS = {"NCI": 1, "MCI": 2, "AD": 3, "OTHER_DEMENTIA": 4}
VARIANTS = ("FULL", "REDUCED", "IMPUTED")

@dataclass(frozen=True)
class Config:
    TRAIN_PATH: str = "/content/Train_train_all.csv"
    LABELED_EXTERNAL: tuple = (("ROS_MAP2", "/content/ROS_MAP2.csv"), ("ADNI_othern", "/content/ADNI_othern_cogdx.csv"))
    PREDICTION_ONLY: tuple = (("Test_testn", "/content/Test_testn.csv"),)          # labels ignored
    OUTPUT_DIR: str = "/content/cogdx_shift_aware"
    LABEL_COL: str = "cogdx"; ID_COL: str = "ID"
    COHORT_COL: Optional[str] = None            # optional source-cohort column inside the development file
    DIAGNOSTIC_FEATURES: tuple = ("Diagnosis_AD", "Diagnosis_Control")
    DER_FEATURES: tuple = ("KCNH8", "ZEB2", "ST18", "ZNF536")
    AGE_COLS: tuple = ("Age",)
    FORCE_INCLUDE: tuple = ("Age",)
    MEASURED_DER_IDS_PATH: Optional[str] = None  # CSV(ID) of participants with DIRECTLY MEASURED DERs (e.g. 48 ROSMAP)
    BACKEND: str = "autogluon"                  # "autogluon" | "sklearn_debug" (smoke test)
    HOLDOUT_FRACTION: float = 0.25; SEED: int = 42; OUTER_FOLDS: int = 5; INNER_K: int = 5
    TOP_NON_DER_FRACTION: float = 0.50; MIN_NON_DER: int = 4; MAX_NON_DER: int = 60
    USE_SMOTE: bool = True
    MICE_MAX_ITER: int = 20; MICE_TOL: float = 1e-3
    AG_PRESET: str = "best_quality"; AG_TL_FINAL: int = 14400; AG_TL_CV: int = 1800; AG_TL_SHIFT: int = 3600
    AG_BAG_FOLDS: int = 5; AG_STACK: int = 1
    WINSOR: tuple = (0.01, 0.99)
    TARGET_NORM_EXCLUDE_REGEX: str = r"^(Age|PMI.*|.*MMSE.*|.*Education.*|.*Braak.*)$"
    BOOT: int = 2000
    PERM_REPEATS: int = 8; PERM_MAX_ROWS: int = 400
    DO_FEATURE_ANALYSIS: bool = True; DO_LOCO: bool = True
    BASE_VAR_PREFIXES: tuple = ("Braak", "APOE_Status", "last_MMSE", "Years_Education", "Highest_Education_Level", "Gender", "race")
    FEATURE_GROUPS: tuple = (("DER", r"^(KCNH8|ZEB2|ST18|ZNF536)$"), ("Demographics", r"^(Age|Gender|race|APOE|Years_Education|Highest_Education)"),
                             ("Neuropathology", r"^(Braak|PMI|CERAD|NIA|Lewy|TDP)"), ("Cognition", r"MMSE|MoCA"))
CFG = Config()

# cohort-specific cogDx maps (raw code -> harmonised diagnosis).  VERIFY each against its data dictionary.
_STD = {1: "NCI", 2: "MCI", 3: "MCI", 4: "AD", 5: "AD", 6: "OTHER_DEMENTIA"}
COHORT_COGDX_MAPS = {"DEVELOPMENT": dict(_STD), "ROS_MAP2": dict(_STD), "ADNI_othern": dict(_STD)}

def log(*a): print(*a, flush=True)
def _arr(df): return np.array(df, dtype=float, copy=True)        # writable ndarray (sklearn imputer rejects read-only views)

# ============================================================================== DATA, AUDITS
def harmonize_cogdx(df, cohort, audit):
    d = df.copy()
    if CFG.LABEL_COL not in d: return d
    raw = pd.to_numeric(d[CFG.LABEL_COL], errors="coerce"); mp = COHORT_COGDX_MAPS[cohort]
    bad = sorted(set(raw.dropna().astype(int)) - set(mp))
    if bad: raise ValueError(f"{cohort}: unmapped cogDx codes {bad}")
    d[CFG.LABEL_COL] = raw.map(mp).map(FINAL_CLASS)
    for code, n in raw.value_counts(dropna=False).items():
        h = "MISSING" if pd.isna(code) else mp[int(code)]
        audit.append(dict(cohort=cohort, original_code=code, harmonized=h, model_class=np.nan if h == "MISSING" else FINAL_CLASS[h], n=int(n)))
    return d[d[CFG.LABEL_COL].notna()].copy()

def numeric_features(dev):
    ex = {CFG.ID_COL, CFG.LABEL_COL, *CFG.DIAGNOSTIC_FEATURES, *( [CFG.COHORT_COL] if CFG.COHORT_COL else [])}; out = []
    for c in dev.columns:
        if c in ex: continue
        x = pd.to_numeric(dev[c], errors="coerce")
        if x.notna().sum() >= 10 and x.nunique() >= 2: out.append(c)
    return out

def leakage_audit(dev_full, evals, feats, outdir):
    def h(df): return set(pd.util.hash_pandas_object(df.reindex(columns=feats).apply(pd.to_numeric, errors="coerce").round(6), index=False).tolist())
    dh = h(dev_full); dids = set(dev_full[CFG.ID_COL].astype(str)) if CFG.ID_COL in dev_full else set(); r1, r2 = [], []
    for nm, td in evals.items():
        ids = set(td[CFG.ID_COL].astype(str)) if CFG.ID_COL in td else set(); miss = [f for f in feats if f not in td.columns]
        r1.append(dict(cohort=nm, n=len(td), id_overlap_with_dev=len(ids & dids), duplicate_feature_rows_with_dev=len(h(td) & dh)))
        r2.append(dict(cohort=nm, expected=len(feats), missing=len(miss), missing_fraction=len(miss) / max(1, len(feats)),
                       missing_DERs=";".join(d for d in CFG.DER_FEATURES if d in miss), examples=";".join(miss[:12])))
        if r1[-1]["id_overlap_with_dev"] or r1[-1]["duplicate_feature_rows_with_dev"]: log(f"!! LEAKAGE WARNING {nm}: {r1[-1]} (ID collisions across cohorts possible - inspect)")
    pd.DataFrame(r1).to_csv(outdir / "leakage_audit.csv", index=False); pd.DataFrame(r2).to_csv(outdir / "feature_coverage.csv", index=False)

# ============================================================================== SHIFT DIAGNOSTICS (descriptive; change nothing)
def asmd_table(dev, evals, feats, outdir):
    rows = []
    for nm, td in evals.items():
        for f in feats:
            if f not in td: continue
            x, z = pd.to_numeric(dev[f], errors="coerce").dropna(), pd.to_numeric(td[f], errors="coerce").dropna()
            if len(x) < 5 or len(z) < 5: continue
            sd = np.sqrt((x.var(ddof=1) + z.var(ddof=1)) / 2); s = np.nan if sd == 0 else (z.mean() - x.mean()) / sd
            rows.append(dict(cohort=nm, feature=f, is_DER=f in CFG.DER_FEATURES, dev_mean=x.mean(), cohort_mean=z.mean(), SMD=s, abs_SMD=abs(s) if pd.notna(s) else np.nan))
    T = pd.DataFrame(rows); T.to_csv(outdir / "shift_asmd.csv", index=False)
    for nm, g in T.groupby("cohort"):
        top = g.nlargest(25, "abs_SMD").sort_values("abs_SMD"); plt.figure(figsize=(9, 7))
        plt.barh(top.feature, top.abs_SMD, color=["#C44E52" if d else "#4C72B0" for d in top.is_DER]); plt.axvline(.1, c="gray", ls="--"); plt.axvline(.2, c="k", ls=":")
        plt.xlabel("Absolute standardized mean difference"); plt.title(f"{nm} vs development"); plt.tight_layout(); plt.savefig(outdir / f"shift_asmd_{nm}.png", dpi=250); plt.close()
    return T

def prior_shift_table(dev, evals, outdir):
    rows = []; dv = dev[CFG.LABEL_COL].astype(int).value_counts().reindex(CLS, fill_value=0)
    for nm, td in evals.items():
        if CFG.LABEL_COL not in td: continue
        tv = td[CFG.LABEL_COL].astype(int).value_counts().reindex(CLS, fill_value=0)
        pv = chi2_contingency(np.vstack([dv, tv]) [:, (dv + tv) > 0])[1]
        for c in CLS: rows.append(dict(cohort=nm, cls=CLS_NAMES[c], dev_prop=dv[c] / dv.sum(), cohort_prop=tv[c] / max(1, tv.sum()), n=int(tv[c]), chi2_p_overall=pv))
    pd.DataFrame(rows).to_csv(outdir / "shift_class_prior.csv", index=False)

def domain_classifier_auc(dev, evals, feats, ders, outdir):
    """Can a classifier tell development from the evaluation cohort?  AUC ~0.5 = no covariate shift.  Reported for
       all features / non-DER / DER-only / Age-only to show WHICH block carries the shift.  Diagnostic only."""
    rows = []; non = [f for f in feats if f not in ders]; age = [a for a in CFG.AGE_COLS if a in feats]
    sets = {"all": feats, "non_DER": non, "DER_only": ders, "Age_only": age}
    for nm, td in evals.items():
        for sname, cols in sets.items():
            cols = [c for c in cols if c in td.columns]
            if not cols: continue
            X = pd.concat([dev[cols], td[cols]]).apply(pd.to_numeric, errors="coerce"); y = np.r_[np.zeros(len(dev)), np.ones(len(td))]
            aucs = []
            for s in range(3):
                clf = make_pipeline(SimpleImputer(strategy="median", keep_empty_features=True), StandardScaler(), LogisticRegression(C=.1, max_iter=500, class_weight="balanced"))
                p = cross_val_predict(clf, _arr(X), y, cv=StratifiedKFold(5, shuffle=True, random_state=s), method="predict_proba")[:, 1]; aucs.append(roc_auc_score(y, p))
            rows.append(dict(cohort=nm, feature_block=sname, n_features=len(cols), domain_AUC=np.mean(aucs), domain_AUC_sd=np.std(aucs)))
    D = pd.DataFrame(rows); D.to_csv(outdir / "shift_domain_classifier_auc.csv", index=False)
    if len(D):
        P = D.pivot(index="feature_block", columns="cohort", values="domain_AUC"); P.plot.bar(figsize=(7, 4), rot=0); plt.axhline(.5, c="gray", ls="--")
        plt.ylabel("Domain-classifier AUC (0.5 = indistinguishable)"); plt.tight_layout(); plt.savefig(outdir / "shift_domain_classifier_auc.png", dpi=250); plt.close()
    return D

def der_provenance(frames, ders, non_cols, outdir):
    """PMM-filled values repeat donor values (low unique fraction) and are near-deterministic functions of covariates (high CV R2)."""
    rows = []
    for nm, df in frames.items():
        for d in ders:
            if d not in df: continue
            x = pd.to_numeric(df[d], errors="coerce"); m = x.notna().to_numpy(); n = int(m.sum())
            if n < 20: rows.append(dict(cohort=nm, DER=d, n=n)); continue
            cols = [c for c in non_cols if c in df.columns]; X = df[cols].apply(pd.to_numeric, errors="coerce")
            try: p = cross_val_predict(make_pipeline(SimpleImputer(strategy="median", keep_empty_features=True), StandardScaler(), RidgeCV(alphas=np.logspace(-1, 3, 9))), _arr(X)[m], x[m].to_numpy(), cv=KFold(5, shuffle=True, random_state=0)); r2 = r2_score(x[m], p)
            except Exception: r2 = np.nan
            vc = x[m].value_counts(); rows.append(dict(cohort=nm, DER=d, n=n, unique_fraction=x[m].nunique() / n, top_value_share=vc.iloc[0] / n, cv_R2_from_covariates=r2))
    pd.DataFrame(rows).to_csv(outdir / "shift_DER_provenance.csv", index=False)

# ============================================================================== SHIFT STRATEGIES
@dataclass(frozen=True)
class ShiftSpec:
    name: str; clip: bool = False; age_mode: str = "raw"; der_adjust: bool = False
SOURCE_SPECS = (ShiftSpec("S0_primary"), ShiftSpec("S1_winsorize", clip=True),
                ShiftSpec("S2_winsorize_DER_adjusted", clip=True, der_adjust=True), ShiftSpec("S3_winsorize_age_free", clip=True, age_mode="drop"))

def quantile_map_to_source(target, source, cols):
    """TRANSDUCTIVE: maps each column of the evaluation cohort onto the development distribution using the cohort's own
       (unlabeled) ranks.  Never use for claims of independent validation."""
    out = target.copy()
    for c in cols:
        if c not in out or c not in source: continue
        t = pd.to_numeric(out[c], errors="coerce"); s = pd.to_numeric(source[c], errors="coerce").dropna().to_numpy(); m = t.notna()
        if m.sum() < 5 or len(s) < 5: continue
        u = ((t[m].rank(method="average") - .5) / m.sum()).to_numpy(); out.loc[m, c] = np.quantile(s, u)
    return out

def noncl_cols(dev, feats):
    return [f for f in feats if f not in CFG.DER_FEATURES and not re.search(CFG.TARGET_NORM_EXCLUDE_REGEX, f)
            and pd.to_numeric(dev[f], errors="coerce").nunique() > 10]

def em_prior_adapt(P, prior_source, iters=100):
    """TRANSDUCTIVE (Saerens et al.): estimate target class priors from unlabeled predictions and re-weight posteriors."""
    ps = np.asarray(prior_source, float); pt = ps.copy()
    for _ in range(iters):
        A = P * (pt / ps); A = A / A.sum(1, keepdims=True); new = A.mean(0)
        if np.abs(new - pt).max() < 1e-6: pt = new; break
        pt = new
    A = P * (pt / ps); return A / A.sum(1, keepdims=True), pt

# ============================================================================== PREPROCESSOR
class VariantPreprocessor:
    """Everything learned (bounds, medians, MI selection, residualisation, imputer, scaler) comes from the partition given to fit()."""
    def __init__(self, cand_non_der, ders, variant, seed, spec=SOURCE_SPECS[0]):
        self.cand, self.ders, self.variant, self.seed, self.spec = list(cand_non_der), list(ders), variant, seed, spec
        self.use_der = variant in ("FULL", "IMPUTED") and len(self.ders) > 0
    def _num(self, df, cols):
        z = df.reindex(columns=cols).copy()
        for c in cols:
            z[c] = pd.to_numeric(z[c], errors="coerce")
            if self.spec.clip and c in self.bounds: z[c] = z[c].clip(*self.bounds[c])
        return z
    def _imp(self, seed):
        return IterativeImputer(estimator=BayesianRidge(), max_iter=CFG.MICE_MAX_ITER, tol=CFG.MICE_TOL, random_state=seed, initial_strategy="median",
                                imputation_order="ascending", skip_complete=False, keep_empty_features=True, sample_posterior=False)  # deterministic
    def _nd(self, df):
        A = self.nd_imputer.transform(_arr(self._num(df, self.cand)))[:, self.sel_idx]; return self.nd_scaler.transform(A)
    def _frame(self, df):
        z = self._num(df, self.model_features)
        if self.spec.der_adjust and self.use_der:
            N = self._nd(df)
            for d in self.ders: z[d] = z[d].to_numpy() - self.ridge[d].predict(N)
        return z
    def fit(self, df, y):
        self.cand = [c for c in self.cand if not (self.spec.age_mode == "drop" and c in CFG.AGE_COLS)]; self.bounds = {}
        if self.spec.clip:
            raw = df.reindex(columns=self.cand + self.ders).apply(pd.to_numeric, errors="coerce")
            for c in raw:
                x = raw[c].dropna()
                if x.nunique() > 2 and len(x) >= 20: self.bounds[c] = (x.quantile(CFG.WINSOR[0]), x.quantile(CFG.WINSOR[1]))
        Zc = self._num(df, self.cand); self.nd_imputer = SimpleImputer(strategy="median", keep_empty_features=True).fit(_arr(Zc)); A = self.nd_imputer.transform(_arr(Zc))
        mi = mutual_info_classif(A, np.asarray(y), random_state=self.seed)
        rk = pd.DataFrame({"feature": self.cand, "mi": mi}).sort_values(["mi", "feature"], ascending=[False, True])
        n = min(CFG.MAX_NON_DER, len(rk), max(CFG.MIN_NON_DER, int(np.ceil(len(rk) * CFG.TOP_NON_DER_FRACTION)))); sel = rk.head(n).feature.tolist()
        for c in CFG.FORCE_INCLUDE:
            if c in self.cand and c not in sel: sel.append(c)
        self.selected_non_der = sel; self.mi_table = rk.assign(selected=rk.feature.isin(sel)); self.sel_idx = [self.cand.index(c) for c in sel]
        self.nd_scaler = StandardScaler().fit(A[:, self.sel_idx])
        self.model_features = list(sel) + (list(self.ders) if self.use_der else []); ztr = self._num(df, self.model_features)
        if self.spec.der_adjust and self.use_der:     # residualise each DER on selected covariates; cross-fitted for training rows
            N = self.nd_scaler.transform(A[:, self.sel_idx]); self.ridge = {}
            for d in self.ders:
                m = ztr[d].notna().to_numpy(); self.ridge[d] = RidgeCV(alphas=np.logspace(-2, 3, 12)).fit(N[m], ztr[d].to_numpy()[m]); cf = np.zeros(len(ztr))
                for tr, va in KFold(CFG.INNER_K, shuffle=True, random_state=self.seed).split(N):
                    mm = m[tr]; cf[va] = RidgeCV(alphas=np.logspace(-2, 3, 12)).fit(N[tr][mm], ztr[d].to_numpy()[tr][mm]).predict(N[va])
                ztr[d] = ztr[d].to_numpy() - cf
        self.imputer = self._imp(self.seed).fit(_arr(ztr))                    # observed DERs retained when fitting
        if self.variant == "IMPUTED" and self.use_der:                        # cross-fitted reconstruction for training rows
            A0 = np.zeros(ztr.shape)
            for tr, va in KFold(CFG.INNER_K, shuffle=True, random_state=self.seed).split(ztr):
                im = self._imp(self.seed + 7).fit(_arr(ztr.iloc[tr])); zm = ztr.iloc[va].copy(); zm[self.ders] = np.nan; A0[va] = im.transform(_arr(zm))
        else: A0 = self.imputer.transform(_arr(ztr))
        self.scaler = StandardScaler().fit(A0); self.train_matrix_ = pd.DataFrame(self.scaler.transform(A0), columns=self.model_features)
        return self
    def stage_impute(self, df, mask_der=None):
        z = self._frame(df)
        if (self.variant == "IMPUTED") if mask_der is None else mask_der:
            for d in self.ders: z[d] = np.nan                                   # complete masking: no observed DER can reach the model
        return self.imputer.transform(_arr(z))
    def stage_project(self, A0): return pd.DataFrame(self.scaler.transform(A0), columns=self.model_features)
    def transform(self, df, mask_der=None):
        o = self.stage_project(self.stage_impute(df, mask_der)); o.index = df.index; return o

# ============================================================================== IMBALANCE + MODELS
def _simple_smote(X, y, seed, k=5):
    rng = np.random.default_rng(seed); X = np.asarray(X, float); y = np.asarray(y); cnt = pd.Series(y).value_counts(); tgt = cnt.max(); Xs, ys = [X], [y]
    for c, n in cnt.items():
        if n >= tgt: continue
        Xc = X[y == c]
        if len(Xc) < 2: Xs.append(Xc[rng.integers(0, len(Xc), tgt - n)]); ys.append(np.full(tgt - n, c)); continue
        nb = NearestNeighbors(n_neighbors=min(k + 1, len(Xc))).fit(Xc).kneighbors(Xc, return_distance=False)[:, 1:]
        i = rng.integers(0, len(Xc), tgt - n); j = nb[i, rng.integers(0, nb.shape[1], tgt - n)]
        Xs.append(Xc[i] + rng.random((tgt - n, 1)) * (Xc[j] - Xc[i])); ys.append(np.full(tgt - n, c))
    return np.vstack(Xs), np.concatenate(ys)

def rebalance(X, y, seed):
    """SMOTE: training partitions only, after the split, after every learned transform."""
    y = pd.Series(np.asarray(y), name=CFG.LABEL_COL).reset_index(drop=True); X = X.reset_index(drop=True)
    if not CFG.USE_SMOTE: return X, y
    mn = int(y.value_counts().min())
    if SMOTE is not None and mn >= 2: A, b = SMOTE(random_state=seed, k_neighbors=max(1, min(5, mn - 1))).fit_resample(X, y)
    else: A, b = _simple_smote(X, y, seed)
    return pd.DataFrame(A, columns=X.columns), pd.Series(b, name=CFG.LABEL_COL)

class Model:
    def __init__(self, impl, kind, info): self.impl, self.kind, self.info = impl, kind, info
    def predict_proba(self, X):
        P = self.impl.predict_proba(X) if self.kind == "autogluon" else pd.DataFrame(self.impl.predict_proba(X), columns=self.impl.classes_)
        P = P.rename(columns=int).reindex(columns=list(CLS), fill_value=0.0); P = P.div(P.sum(axis=1).replace(0, 1), axis=0); P.index = X.index; return P
    def predict(self, X): return pd.Series(CLS[self.predict_proba(X).to_numpy().argmax(1)], index=X.index)

def fit_model(X, y, path, tag, time_limit, seed):
    X = X.reset_index(drop=True); y = pd.Series(np.asarray(y)).reset_index(drop=True)
    if CFG.BACKEND == "sklearn_debug":
        from sklearn.ensemble import HistGradientBoostingClassifier
        return Model(HistGradientBoostingClassifier(max_iter=60, random_state=seed).fit(X, y), "sk", {"mode": "sklearn_debug"})
    from autogluon.tabular import TabularPredictor
    shutil.rmtree(path, ignore_errors=True); D = X.copy(); D[CFG.LABEL_COL] = y; mode = "primary"
    hp = {"GBM": [{"extra_trees": True}, {}], "CAT": {}, "XGB": {}, "RF": {}, "XT": {}, "KNN": {"weights": "distance"}, "NN_TORCH": {}, "LR": {}}
    try:
        p = TabularPredictor(label=CFG.LABEL_COL, path=str(path), problem_type="multiclass", eval_metric="balanced_accuracy")
        p.fit(train_data=D, presets=CFG.AG_PRESET, time_limit=time_limit, hyperparameters=hp, num_bag_folds=CFG.AG_BAG_FOLDS, num_stack_levels=CFG.AG_STACK, verbosity=1)
    except Exception as e:
        log(f"[{tag}] primary fit failed -> FALLBACK: {e}"); mode = f"FALLBACK({type(e).__name__})"; shutil.rmtree(path, ignore_errors=True)
        p = TabularPredictor(label=CFG.LABEL_COL, path=str(path), problem_type="multiclass", eval_metric="balanced_accuracy")
        p.fit(train_data=D, presets="medium_quality", time_limit=min(1800, time_limit), hyperparameters={k: {} for k in ["GBM", "CAT", "XGB", "RF", "XT", "LR"]}, num_bag_folds=5, num_stack_levels=0, verbosity=1)
    try: lb = p.leaderboard(silent=True)[["model", "score_val", "fit_time"]].to_dict("records")
    except Exception: lb = []
    return Model(p, "autogluon", {"mode": mode, "leaderboard": lb})

# ============================================================================== METRICS / STATS
def ece_top(y, P, bins=10):
    conf = P.max(1); hit = (CLS[P.argmax(1)] == y).astype(float); e = 0.0; edges = np.linspace(0, 1, bins + 1)
    for a, b in zip(edges[:-1], edges[1:]):
        m = (conf > a) & (conf <= b)
        if m.any(): e += m.mean() * abs(hit[m].mean() - conf[m].mean())
    return e

def score(y, p, P):
    y, p, P = np.asarray(y).astype(int), np.asarray(p).astype(int), np.asarray(P); present = sorted(np.unique(y))
    aucs = [roc_auc_score(y == c, P[:, i]) for i, c in enumerate(CLS) if 0 < (y == c).sum() < len(y)]
    Y = (y[:, None] == CLS[None, :]).astype(float)
    r = dict(n=len(y), accuracy=accuracy_score(y, p), balanced_accuracy=balanced_accuracy_score(y, p), macro_f1=f1_score(y, p, average="macro", zero_division=0),
             macro_f1_present=f1_score(y, p, labels=present, average="macro", zero_division=0), weighted_f1=f1_score(y, p, average="weighted", zero_division=0),
             macro_ovr_auc_present=float(np.mean(aucs)) if aucs else np.nan, log_loss=log_loss(y, P, labels=list(CLS)), brier=float(((P - Y) ** 2).sum(1).mean()), ECE=ece_top(y, P))
    for c in CLS: r[f"recall_{CLS_NAMES[c]}"] = float((p[y == c] == c).mean()) if (y == c).any() else np.nan
    return r

def mcnemar_midp(b, c):
    n = b + c; return 1.0 if n == 0 else float(min(1, 2 * binom.cdf(min(b, c) - 1, n, .5) + binom.pmf(min(b, c), n, .5)))

def _ba_draws(y, correct, idx):
    K = np.array([(y == c) for c in CLS]).T.astype(np.float32); C = K * correct[:, None]; out = []
    for s in range(0, len(idx), 400):
        ii = idx[s:s + 400]; num, den = C[ii].sum(1), K[ii].sum(1)
        with np.errstate(invalid="ignore", divide="ignore"): out.append(np.nanmean(np.where(den > 0, num / den, np.nan), axis=1))
    return np.concatenate(out)

def paired_report(preds, strategy, outdir):
    """preds[(variant, dataset)] = DataFrame(true, predicted).  McNemar mid-p (overall + per class), paired bootstrap CIs.
       Recovery fraction is returned ONLY when FULL-REDUCED is positive with a CI excluding 0 (otherwise it is meaningless)."""
    rows, boot = [], []; rng = np.random.default_rng(CFG.SEED)
    for ds in sorted({d for _, d in preds}):
        V = {v: preds[(v, ds)] for v in VARIANTS if (v, ds) in preds}
        if len(V) < 3: continue
        y = V["FULL"].true.to_numpy(); cor = {v: (d.predicted.to_numpy() == y).astype(float) for v, d in V.items()}
        for a, b in [("FULL", "REDUCED"), ("IMPUTED", "REDUCED"), ("FULL", "IMPUTED")]:
            for st in ["ALL"] + [int(c) for c in CLS if (y == c).any()]:
                m = np.ones(len(y), bool) if st == "ALL" else (y == st)
                bb = int(((cor[a] == 1) & (cor[b] == 0) & m).sum()); cc = int(((cor[a] == 0) & (cor[b] == 1) & m).sum()); OR = (bb + .5) / (cc + .5); se = np.sqrt(1 / (bb + .5) + 1 / (cc + .5))
                rows.append(dict(strategy=strategy, dataset=ds, contrast=f"{a}_vs_{b}", stratum=st, b_first_only=bb, c_second_only=cc, midp=mcnemar_midp(bb, cc), OR=OR, OR_lo=OR * np.exp(-1.96 * se), OR_hi=OR * np.exp(1.96 * se)))
        idx = rng.integers(0, len(y), (CFG.BOOT, len(y))); B = {v: _ba_draws(y, cor[v], idx) for v in cor}; pt = {v: balanced_accuracy_score(y, V[v].predicted) for v in V}
        fr, ir, fi = B["FULL"] - B["REDUCED"], B["IMPUTED"] - B["REDUCED"], B["FULL"] - B["IMPUTED"]; lo, hi = np.percentile(fr, [2.5, 97.5]); dpt = pt["FULL"] - pt["REDUCED"]
        ok = dpt > 0 and lo > 0
        boot.append(dict(strategy=strategy, dataset=ds, **{f"BA_{v}": pt[v] for v in pt}, FULL_minus_REDUCED=dpt, FR_lo=lo, FR_hi=hi, IMPUTED_minus_REDUCED=pt["IMPUTED"] - pt["REDUCED"],
                         IR_lo=np.percentile(ir, 2.5), IR_hi=np.percentile(ir, 97.5), FULL_minus_IMPUTED=pt["FULL"] - pt["IMPUTED"], FI_lo=np.percentile(fi, 2.5), FI_hi=np.percentile(fi, 97.5),
                         recovery_pct=100 * (pt["IMPUTED"] - pt["REDUCED"]) / dpt if ok else np.nan, recovery_reportable=ok,
                         DER_effect_verdict="DER benefit supported" if ok else ("DER harm/none (FULL<=REDUCED)" if dpt <= 0 else "not distinguishable from zero")))
    R, Bt = pd.DataFrame(rows), pd.DataFrame(boot); R.to_csv(outdir / f"paired_mcnemar_{strategy}.csv", index=False); Bt.to_csv(outdir / f"paired_bootstrap_{strategy}.csv", index=False); return Bt

# ============================================================================== DER RECONSTRUCTION (held-out observed values)
def der_reconstruction_eval(dev, cols, ders, outdir, measured_mask=None):
    """Out-of-fold, on HELD-OUT OBSERVED values.  single: one DER masked; all: all DERs masked together (the Imputed-model scenario);
       baseline = training-fold median.  Optional restriction to participants with MEASURED DERs."""
    Z = dev.reindex(columns=cols).apply(pd.to_numeric, errors="coerce").reset_index(drop=True); ders = [d for d in ders if d in cols]; rows = []
    meas = None if measured_mask is None else np.asarray(measured_mask)
    mk = lambda: IterativeImputer(estimator=BayesianRidge(), max_iter=CFG.MICE_MAX_ITER, random_state=CFG.SEED, initial_strategy="median", keep_empty_features=True)
    for scen in ["single", "all"]:
        st = {d: (np.full(len(Z), np.nan), np.full(len(Z), np.nan)) for d in ders}
        for tr, va in KFold(CFG.INNER_K, shuffle=True, random_state=CFG.SEED).split(Z):
            im_all = mk().fit(_arr(Z.iloc[tr])) if scen == "all" else None
            for d in ders:
                im = im_all if scen == "all" else mk().fit(_arr(Z.iloc[tr])); Zv = Z.iloc[va].copy()
                for dd in (ders if scen == "all" else [d]): Zv[dd] = np.nan
                st[d][0][va] = im.transform(_arr(Zv))[:, cols.index(d)]; st[d][1][va] = Z.iloc[tr][d].median()
        for d in ders:
            for sub, m in [("all_rows", Z[d].notna().to_numpy())] + ([("measured_only", Z[d].notna().to_numpy() & meas)] if meas is not None else []):
                if m.sum() < 10: rows.append(dict(DER=d, scenario=scen, subset=sub, status="insufficient", n_evaluated=int(m.sum()))); continue
                t, p, b = Z[d].to_numpy()[m], st[d][0][m], st[d][1][m]
                rows.append(dict(DER=d, scenario=scen, subset=sub, status="ok", n_observed_total=int(Z[d].notna().sum()), n_evaluated=int(m.sum()), MAE=mean_absolute_error(t, p), RMSE=mean_squared_error(t, p) ** .5,
                                 R2=r2_score(t, p), Spearman=spearmanr(t, p)[0], MAE_baseline=mean_absolute_error(t, b), skill_vs_baseline=1 - mean_absolute_error(t, p) / mean_absolute_error(t, b)))
    R = pd.DataFrame(rows); R.to_csv(outdir / "der_reconstruction_accuracy.csv", index=False)
    ok = R[R.status == "ok"]
    if len(ok): ok.pivot_table(index="DER", columns=["scenario", "subset"], values="R2").plot.bar(figsize=(8, 4.5), rot=0); plt.axhline(0, c="k", lw=.8); plt.ylabel("Out-of-fold R2"); plt.tight_layout(); plt.savefig(outdir / "der_reconstruction_accuracy.png", dpi=250); plt.close()
    return R

# ============================================================================== STRATIFIED PERFORMANCE, CALIBRATION
def age_range_performance(dev, preds_age, outdir, tag):
    """Performance inside vs outside the development Age range (and development age tertiles) - locates Age-shift damage."""
    a = [c for c in CFG.AGE_COLS if c in dev.columns]
    if not a: return
    ag = pd.to_numeric(dev[a[0]], errors="coerce").dropna(); lo, hi = ag.quantile([.01, .99]); t1, t2 = ag.quantile([1 / 3, 2 / 3]); rows = []
    for (variant, ds), df in preds_age.items():
        age = df["Age"].to_numpy(); y, p = df.true.to_numpy(), df.predicted.to_numpy()
        strata = {"below_dev_p1": age < lo, "within_dev_p1_p99": (age >= lo) & (age <= hi), "above_dev_p99": age > hi, "dev_tertile_low": age <= t1, "dev_tertile_mid": (age > t1) & (age <= t2), "dev_tertile_high": age > t2}
        for s, m in strata.items():
            if m.sum() >= 30 and len(np.unique(y[m])) >= 2:
                rows.append(dict(strategy=tag, variant=variant, dataset=ds, age_stratum=s, n=int(m.sum()), accuracy=accuracy_score(y[m], p[m]), balanced_accuracy=balanced_accuracy_score(y[m], p[m])))
    pd.DataFrame(rows).to_csv(outdir / f"performance_by_age_range_{tag}.csv", index=False)

def fit_temperature(P, y):
    L = np.log(np.clip(P, 1e-9, 1)); f = lambda T: log_loss(y, np.exp(L / T) / np.exp(L / T).sum(1, keepdims=True), labels=list(CLS))
    return float(minimize_scalar(f, bounds=(.25, 8), method="bounded").x)
def apply_temperature(P, T): A = np.exp(np.log(np.clip(P, 1e-9, 1)) / T); return A / A.sum(1, keepdims=True)

# ============================================================================== FEATURE ANALYSIS (per model, original-variable level)
def base_variable(f):
    for p in CFG.BASE_VAR_PREFIXES:
        if f == p or f.startswith(p + "_"): return p
    return f
def group_of(name):
    for g, rx in CFG.FEATURE_GROUPS:
        if re.search(rx, name, flags=re.I): return g
    return "Other"

def _blocks(model, X, y, R):
    P = model.predict_proba(X).to_numpy(); n = len(y)
    return np.array([(balanced_accuracy_score(y, CLS[P[r * n:(r + 1) * n].argmax(1)]), log_loss(y, P[r * n:(r + 1) * n], labels=list(CLS))) for r in range(R)])

def permuted_scores(prep, model, df, y, cols, stage, R, rng):
    """Joint permutation of `cols` (one shared row shuffle).  raw: shuffle raw covariates and rerun the WHOLE pipeline.
       post_impute: shuffle the post-imputation matrix (measured DER in FULL, RECONSTRUCTED DER in IMPUTED)."""
    n = len(df); df = df.reset_index(drop=True)
    if stage == "raw":
        parts = []
        for _ in range(R): d = df.copy(); d[cols] = d[cols].to_numpy()[rng.permutation(n)]; parts.append(d)
        X = prep.transform(pd.concat(parts, ignore_index=True))
    else:
        A0 = prep.stage_impute(df); ci = [prep.model_features.index(c) for c in cols]; bl = []
        for _ in range(R): B = A0.copy(); B[:, ci] = A0[rng.permutation(n)][:, ci]; bl.append(B)
        X = prep.stage_project(np.vstack(bl))
    return _blocks(model, X, y, R)

def _sub(td):
    if len(td) <= CFG.PERM_MAX_ROWS: return td
    f = CFG.PERM_MAX_ROWS / len(td); return pd.concat([g.sample(max(1, int(round(len(g) * f))), random_state=CFG.SEED) for _, g in td.groupby(CFG.LABEL_COL)])

def run_feature_analysis(fitted, eval_sets, dev, outdir):
    fd = outdir / "feature_analysis"; fd.mkdir(exist_ok=True); rng = np.random.default_rng(CFG.SEED); R = CFG.PERM_REPEATS; ev = {k: _sub(v).reset_index(drop=True) for k, v in eval_sets.items()}; allv, allg = [], []
    for variant, F in fitted.items():
        prep, model = F["prep"], F["model"]; log(f"[feature analysis] {variant}"); vars_ = {}
        for f in prep.selected_non_der: vars_.setdefault(base_variable(f), []).append(f)
        units = [(b, c, "raw") for b, c in vars_.items()] + [(d, [d], "post_impute") for d in (prep.ders if prep.use_der else [])]
        for ds, df in ev.items():
            y = df[CFG.LABEL_COL].astype(int).to_numpy(); base = _blocks(model, prep.transform(df), y, 1)[0]
            for name, cols, stage in units:
                s = permuted_scores(prep, model, df, y, cols, stage, R, rng)
                allv.append(dict(variant=variant, dataset=ds, variable=name, n_columns=len(cols), group=group_of(name), stage=stage, imp_dLL=s[:, 1].mean() - base[1], imp_dLL_se=s[:, 1].std(ddof=1) / np.sqrt(R), imp_dBA=base[0] - s[:, 0].mean()))
            groups = {}
            for name, cols, stage in units:
                if stage == "raw": groups.setdefault(group_of(name), []).extend(cols)
            for g, cols in groups.items():
                s = permuted_scores(prep, model, df, y, cols, "raw", R, rng); allg.append(dict(variant=variant, dataset=ds, group=g, imp_dLL=s[:, 1].mean() - base[1], imp_dBA=base[0] - s[:, 0].mean()))
            if prep.use_der:
                s = permuted_scores(prep, model, df, y, prep.ders, "post_impute", R, rng)
                allg.append(dict(variant=variant, dataset=ds, group="DER_joint(" + ("reconstructed" if variant == "IMPUTED" else "observed") + ")", imp_dLL=s[:, 1].mean() - base[1], imp_dBA=base[0] - s[:, 0].mean()))
    V = pd.DataFrame(allv); V.to_csv(fd / "variable_importance_by_dataset.csv", index=False); V["v"] = V.imp_dLL_se ** 2
    P = V.groupby(["variant", "variable", "group", "stage"]).agg(imp_dLL=("imp_dLL", "mean"), v=("v", "sum"), imp_dBA=("imp_dBA", "mean"), k=("dataset", "size")).reset_index(); P["imp_dLL_se"] = np.sqrt(P.v) / P.k
    P["rank"] = P.groupby("variant").imp_dLL.rank(ascending=False).astype(int); P = P.drop(columns=["v", "k"]).sort_values(["variant", "rank"]); P.to_csv(fd / "variable_importance_all_models.csv", index=False)
    for v, g in P.groupby("variant"): g.to_csv(fd / f"variable_importance_{v}.csv", index=False)
    G = pd.DataFrame(allg); G.to_csv(fd / "group_importance_by_dataset.csv", index=False); Gp = G.groupby(["group", "variant"]).imp_dLL.mean().unstack(1); Gp.to_csv(fd / "group_importance.csv")
    W = P.pivot_table(index="variable", columns="variant", values="imp_dLL"); ab = pd.DataFrame(index=W.index)
    for v in ["REDUCED", "IMPUTED"]:
        if v in W and "FULL" in W: ab[f"delta_{v}_minus_FULL"] = W[v] - W["FULL"]
    ab["group"] = [group_of(i) for i in ab.index]; ab.to_csv(fd / "importance_absorption_vs_FULL.csv")
    if "IMPUTED" in fitted:   # which covariate families reconstruct the DERs (standardised BayesianRidge coefficients, final iteration)
        pr = fitted["IMPUTED"]["prep"]; Z = pr._frame(dev); sd = Z.std(); last = {}
        for t in pr.imputer.imputation_sequence_:
            if pr.model_features[t.feat_idx] in pr.ders: last[pr.model_features[t.feat_idx]] = t
        rows = []
        for d, t in last.items():
            for nb, c in zip(t.neighbor_feat_idx, t.estimator.coef_ * sd.iloc[t.neighbor_feat_idx].to_numpy() / (sd[d] if sd[d] > 0 else 1)):
                if pr.model_features[nb] not in pr.ders: rows.append(dict(DER=d, driver=pr.model_features[nb], variable=base_variable(pr.model_features[nb]), std_coef=c, abs_std_coef=abs(c)))
        if rows:
            D = pd.DataFrame(rows); D.sort_values(["DER", "abs_std_coef"], ascending=[True, False]).to_csv(fd / "der_reconstruction_drivers.csv", index=False)
            D.groupby(["DER", "variable"]).abs_std_coef.sum().reset_index().sort_values(["DER", "abs_std_coef"], ascending=[True, False]).to_csv(fd / "der_reconstruction_drivers_by_variable.csv", index=False)
    col = {"DER": "#d4a017", "Demographics": "#4c78a8", "Cognition": "#59a14f", "Neuropathology": "#b07aa1", "Other": "#bab0ac"}; vs = [v for v in VARIANTS if v in set(P.variant)]
    fig, ax = plt.subplots(1, len(vs), figsize=(6 * len(vs), 6), squeeze=False)
    for a, v in zip(ax[0], vs):
        g = P[P.variant == v].nsmallest(15, "rank").iloc[::-1]; a.barh(g.variable, g.imp_dLL, xerr=1.96 * g.imp_dLL_se, color=[col.get(x, "#bab0ac") for x in g.group]); a.set_title(f"{v}: top variables"); a.set_xlabel("Permutation importance (Δ log-loss)")
    fig.legend([plt.Rectangle((0, 0), 1, 1, color=c) for c in col.values()], col.keys(), loc="lower center", ncol=5, frameon=False); plt.tight_layout(rect=(0, .05, 1, 1)); plt.savefig(fd / "fig_importance_per_model.png", dpi=250); plt.close()
    Gp.plot.bar(figsize=(9, 5), rot=25); plt.ylabel("Joint-permutation importance (Δ log-loss)"); plt.tight_layout(); plt.savefig(fd / "fig_group_importance.png", dpi=250); plt.close()
    c = [x for x in ab.columns if x.startswith("delta_")]
    if c: ab.reindex(ab[c].abs().max(axis=1).sort_values(ascending=False).index).head(12).iloc[::-1][c].plot.barh(figsize=(8, 6)); plt.axvline(0, c="k", lw=.8); plt.xlabel("Δ importance vs FULL"); plt.tight_layout(); plt.savefig(fd / "fig_absorption.png", dpi=250); plt.close()

# ============================================================================== MAIN
def evaluate(model, prep, df, transform=None):
    d = transform(df) if transform else df; return model.predict_proba(prep.transform(d))

def main():
    out = Path(CFG.OUTPUT_DIR); [(out / s).mkdir(parents=True, exist_ok=True) for s in ["predictions", "bundles", "shift", "strategies"]]; (out / "configuration.json").write_text(json.dumps(asdict(CFG), indent=2, default=str)); audit = []
    train = harmonize_cogdx(pd.read_csv(CFG.TRAIN_PATH), "DEVELOPMENT", audit).drop(columns=list(CFG.DIAGNOSTIC_FEATURES), errors="ignore")
    ext = {n: harmonize_cogdx(pd.read_csv(p), n, audit) for n, p in CFG.LABELED_EXTERNAL if os.path.exists(p)}; ext = {n: d.drop(columns=list(CFG.DIAGNOSTIC_FEATURES), errors="ignore") for n, d in ext.items()}
    pred_only = {n: pd.read_csv(p).drop(columns=[CFG.LABEL_COL] + list(CFG.DIAGNOSTIC_FEATURES), errors="ignore") for n, p in CFG.PREDICTION_ONLY if os.path.exists(p)}
    pd.DataFrame(audit).to_csv(out / "cohort_specific_cogdx_mapping_audit.csv", index=False)
    y_all = train[CFG.LABEL_COL].astype(int); di, hi = train_test_split(np.arange(len(train)), test_size=CFG.HOLDOUT_FRACTION, stratify=y_all, random_state=CFG.SEED)
    dev, hold = train.iloc[di].reset_index(drop=True), train.iloc[hi].reset_index(drop=True); feats = numeric_features(dev)     # feature list from development only
    ders = [d for d in CFG.DER_FEATURES if d in feats]; non = [f for f in feats if f not in ders]
    if not ders: raise ValueError("No DER features available")
    evals = {"UNTOUCHED_HOLDOUT": hold, **ext}; sd = out / "shift"
    leakage_audit(train, {**ext, **pred_only}, feats, out)
    asmd_table(dev, evals, feats, sd); prior_shift_table(dev, evals, sd); domain_classifier_auc(dev, evals, feats, ders, sd); der_provenance({"DEVELOPMENT": dev, **evals, **pred_only}, ders, non, sd)
    meas = dev[CFG.ID_COL].isin(pd.read_csv(CFG.MEASURED_DER_IDS_PATH)[CFG.ID_COL]).to_numpy() if CFG.MEASURED_DER_IDS_PATH else None
    ref = VariantPreprocessor(non, ders, "IMPUTED", CFG.SEED + 999).fit(dev, dev[CFG.LABEL_COL].astype(int)); der_reconstruction_eval(dev, ref.selected_non_der + ders, ders, out, meas)
    Y = dev[CFG.LABEL_COL].astype(int).reset_index(drop=True); cv, rows, preds, preds_age, fitted, info, calib, oofP_store = [], [], {}, {}, {}, {}, [], {}
    def log_pred(strategy, variant, ds, df, P, extra=None):
        p = CLS[P.argmax(1)]; yt = df[CFG.LABEL_COL].astype(int).to_numpy(); frame = pd.DataFrame(dict(true=yt, predicted=p))
        preds[(strategy, variant, ds)] = frame
        if any(a in df for a in CFG.AGE_COLS): preds_age[(strategy, variant, ds)] = frame.assign(Age=pd.to_numeric(df[[a for a in CFG.AGE_COLS if a in df][0]], errors="coerce").to_numpy())
        r = score(yt, p, P); r.update(strategy=strategy, variant=variant, dataset=ds, tier=("TRANSDUCTIVE_NOT_INDEPENDENT" if strategy.startswith("T") else ("SOURCE_ONLY_independent" if ds in ext else "internal")), **(extra or {})); rows.append(r)
    # ---------------- TIER 1: primary S0 with 5-fold OOF ----------------
    S0 = SOURCE_SPECS[0]
    for variant in VARIANTS:
        log(f"\n=== {variant} (S0 primary) ==="); oof = np.zeros((len(dev), 4))
        for k, (tr, va) in enumerate(StratifiedKFold(CFG.OUTER_FOLDS, shuffle=True, random_state=CFG.SEED).split(dev, Y), 1):
            pr = VariantPreprocessor(non, ders, variant, CFG.SEED + k, S0).fit(dev.iloc[tr], Y.iloc[tr]); Xtr, ytr = rebalance(pr.train_matrix_, Y.iloc[tr], CFG.SEED + k)
            m = fit_model(Xtr, ytr, out / f"_cv_{variant}_{k}", f"{variant}-cv{k}", CFG.AG_TL_CV, CFG.SEED + k); P = m.predict_proba(pr.transform(dev.iloc[va])).to_numpy(); oof[va] = P
            r = score(Y.iloc[va], CLS[P.argmax(1)], P); r.update(variant=variant, fold=k, fit_mode=m.info["mode"]); cv.append(r); shutil.rmtree(out / f"_cv_{variant}_{k}", ignore_errors=True)
        r = score(Y, CLS[oof.argmax(1)], oof); r.update(variant=variant, fold="OOF_ALL"); cv.append(r); oofP_store[variant] = oof
        preds[("S0_primary", variant, "INTERNAL_OOF")] = pd.DataFrame(dict(true=Y, predicted=CLS[oof.argmax(1)])); rows.append({**r, "strategy": "S0_primary", "dataset": "INTERNAL_OOF", "tier": "internal"})
        pr = VariantPreprocessor(non, ders, variant, CFG.SEED + 100, S0).fit(dev, Y); Xd, yd = rebalance(pr.train_matrix_, Y, CFG.SEED + 100)
        model = fit_model(Xd, yd, out / f"{variant}_S0_AutoGluon", f"{variant}-final", CFG.AG_TL_FINAL, CFG.SEED + 100); info[("S0_primary", variant)] = model.info; fitted[variant] = dict(prep=pr, model=model); joblib.dump(pr, out / "bundles" / f"{variant}_S0_preprocessor.pkl")
        T = fit_temperature(oof, Y.to_numpy()); mode = dict(fit_mode=model.info["mode"])
        for ds, df in evals.items():
            P = evaluate(model, pr, df).to_numpy(); log_pred("S0_primary", variant, ds, df, P, mode)
            Pc = apply_temperature(P, T); yt = df[CFG.LABEL_COL].astype(int).to_numpy(); a, b = score(yt, CLS[P.argmax(1)], P), score(yt, CLS[Pc.argmax(1)], Pc)
            calib.append(dict(variant=variant, dataset=ds, temperature_from_dev_OOF=T, ECE_before=a["ECE"], ECE_after=b["ECE"], brier_before=a["brier"], brier_after=b["brier"], logloss_before=a["log_loss"], logloss_after=b["log_loss"]))
            pd.DataFrame(dict(ID=df[CFG.ID_COL].to_numpy() if CFG.ID_COL in df else np.arange(len(df)), true=yt, predicted=CLS[P.argmax(1)], **{f"prob_{c}_{CLS_NAMES[c]}": P[:, i] for i, c in enumerate(CLS)})).to_csv(out / "predictions" / f"{variant}_S0_{ds}.csv", index=False)
            # ---------------- TIER 3 (reuses the S0 model; NO refit; unlabeled evaluation features used) ----------------
            if True:   # Tier-3 variants reuse the frozen S0 model (no refit)
                log_pred("T1_DER_quantile_to_source", variant, ds, df, evaluate(model, pr, df, lambda d: quantile_map_to_source(d, dev, ders)).to_numpy())
                log_pred("T2_noncl_quantile_to_source", variant, ds, df, evaluate(model, pr, df, lambda d: quantile_map_to_source(d, dev, noncl_cols(dev, feats) + ders)).to_numpy())
                prior_src = np.ones(4) / 4 if CFG.USE_SMOTE else (Y.value_counts(normalize=True).reindex(CLS, fill_value=1e-3).to_numpy()); Pa, pt = em_prior_adapt(Pc, prior_src)   # EM needs calibrated posteriors: use dev-OOF temperature-scaled probabilities
                log_pred("T3_EM_prior_shift", variant, ds, df, Pa, dict(estimated_prior=";".join(f"{x:.3f}" for x in pt)))
        for nm, td in pred_only.items():
            P = evaluate(model, pr, td).to_numpy(); d = td[[CFG.ID_COL]].copy() if CFG.ID_COL in td else pd.DataFrame(index=range(len(td)))
            d["predicted_class"] = CLS[P.argmax(1)]; d["predicted_label"] = d.predicted_class.map(CLS_NAMES)
            for i, c in enumerate(CLS): d[f"prob_{c}_{CLS_NAMES[c]}"] = P[:, i]
            d.to_csv(out / "predictions" / f"{variant}_S0_{nm}_PREDICTION_ONLY.csv", index=False)
    pd.DataFrame(cv).to_csv(out / "internal_5fold_results.csv", index=False); pd.DataFrame(calib).to_csv(out / "calibration_report.csv", index=False)
    # ---------------- TIER 2: prespecified source-only shift robustness (final fits only) ----------------
    for spec in SOURCE_SPECS[1:]:
        for variant in VARIANTS:
            log(f"\n=== {variant} ({spec.name}) ==="); pr = VariantPreprocessor(non, ders, variant, CFG.SEED + 100, spec).fit(dev, Y); Xd, yd = rebalance(pr.train_matrix_, Y, CFG.SEED + 100)
            model = fit_model(Xd, yd, out / f"{variant}_{spec.name}_AutoGluon", f"{variant}-{spec.name}", CFG.AG_TL_SHIFT, CFG.SEED + 100); info[(spec.name, variant)] = model.info
            for ds, df in evals.items(): log_pred(spec.name, variant, ds, df, evaluate(model, pr, df).to_numpy(), dict(fit_mode=model.info["mode"]))
            shutil.rmtree(out / f"{variant}_{spec.name}_AutoGluon", ignore_errors=True)
    # ---------------- reporting ----------------
    R = pd.DataFrame(rows); R.to_csv(out / "all_results_long.csv", index=False)
    R[R.strategy == "S0_primary"].sort_values("balanced_accuracy", ascending=False).to_csv(out / "primary_leaderboard.csv", index=False)
    boots = []
    for s in sorted({k[0] for k in preds}): boots.append(paired_report({(v, d): f for (st, v, d), f in preds.items() if st == s}, s, out / "strategies"))
    B = pd.concat(boots); B.to_csv(out / "DER_value_by_strategy.csv", index=False)
    for s in sorted({k[0] for k in preds_age}): age_range_performance(dev, {(v, d): f for (st, v, d), f in preds_age.items() if st == s}, out / "shift", s)
    if CFG.DO_LOCO and CFG.COHORT_COL and CFG.COHORT_COL in train:
        L = []; grp = dev[CFG.COHORT_COL].astype(str).to_numpy()
        for tr, te in LeaveOneGroupOut().split(dev, Y, grp):
            if len(te) < 20 or Y.iloc[te].nunique() < 2 or Y.iloc[tr].nunique() < 4: continue
            for variant in VARIANTS:
                pr = VariantPreprocessor(non, ders, variant, CFG.SEED, S0).fit(dev.iloc[tr], Y.iloc[tr]); X, y2 = rebalance(pr.train_matrix_, Y.iloc[tr], CFG.SEED); m = fit_model(X, y2, out / "_loco", "loco", CFG.AG_TL_CV, CFG.SEED)
                P = m.predict_proba(pr.transform(dev.iloc[te])).to_numpy(); r = score(Y.iloc[te], CLS[P.argmax(1)], P); r.update(held_out_dev_cohort=grp[te][0], variant=variant); L.append(r)
        pd.DataFrame(L).to_csv(out / "leave_development_cohort_out.csv", index=False); shutil.rmtree(out / "_loco", ignore_errors=True)
    # strategy comparison figure: DER effect (FULL-REDUCED) with CI, all strategies x external datasets
    E = B[B.dataset.isin(list(ext))].reset_index(drop=True)
    if len(E):
        plt.figure(figsize=(9, max(4, .4 * len(E)))); yy = np.arange(len(E)); pt = E.FULL_minus_REDUCED.to_numpy()
        plt.errorbar(pt, yy, xerr=np.vstack([pt - E.FR_lo, E.FR_hi - pt]), fmt="o", capsize=3, color=["#4C72B0"][0]); plt.axvline(0, c="k"); plt.yticks(yy, E.strategy + " | " + E.dataset); plt.xlabel("FULL − REDUCED balanced accuracy (95% paired bootstrap CI)")
        plt.title("Does adding DERs help? (positive = yes)"); plt.tight_layout(); plt.savefig(out / "DER_effect_by_strategy.png", dpi=250); plt.close()
    if CFG.DO_FEATURE_ANALYSIS: run_feature_analysis(fitted, evals, dev, out)
    (out / "validation_manifest.json").write_text(json.dumps(dict(created=str(datetime.datetime.now()), python=platform.python_version(), backend=CFG.BACKEND,
        tiers={"S0_primary": "strict source-only; only tier valid as independent external validation", "S1-S3": "prespecified source-only shift-robustness sensitivity analyses; all reported",
               "T1-T3": "TRANSDUCTIVE unsupervised domain adaptation: unlabeled evaluation features used at inference; NOT independent validation"},
        imputation="single deterministic IterativeImputer; NOT multiple imputation; fitted with observed DERs; cross-fitted reconstructions for IMPUTED training rows",
        fit_modes={f"{k[0]}|{k[1]}": v.get("mode") for k, v in info.items()}, final_leaderboards={f"{k[0]}|{k[1]}": v.get("leaderboard") for k, v in info.items()}), indent=2, default=str))
    (out / "interpretation_guardrails.txt").write_text("""* Only S0_primary rows with tier SOURCE_ONLY_independent are independent validation. T* rows use unlabeled evaluation features.
* Do NOT choose a shift strategy by external performance; report all.  Report FULL-REDUCED with its CI; if <=0 or CI spans 0 there is no DER benefit and the recovery fraction is undefined.
* DER values in non-snRNA cohorts are PMM-filled (see shift/shift_DER_provenance.csv). A DER that is a function of covariates cannot add independent information to those participants;
  S2 (DER residualised on covariates) estimates the covariate-independent DER signal, and IMPUTED~REDUCED is then expected.
* Prior shift (shift/shift_class_prior.csv) changes accuracy/PPV even for a perfect model; compare balanced accuracy and per-class recall, and see calibration_report.csv.
* Importance is predictive, not causal. IterativeImputer here is single deterministic imputation, not multiple imputation.
""")
    pd.DataFrame([dict(path=str(p.relative_to(out)), bytes=p.stat().st_size) for p in sorted(out.rglob("*")) if p.is_file()]).to_csv(out / "output_inventory.csv", index=False)
    with zipfile.ZipFile(str(out) + "_COMPLETE.zip", "w", zipfile.ZIP_DEFLATED) as z:
        for r, _, fs in os.walk(out):
            for f in fs:
                if "AutoGluon" not in r: z.write(os.path.join(r, f), os.path.relpath(os.path.join(r, f), out.parent))
    log(R[R.strategy == "S0_primary"][["variant", "dataset", "balanced_accuracy", "macro_f1_present", "ECE"]].to_string(index=False)); log(B[["strategy", "dataset", "FULL_minus_REDUCED", "FR_lo", "FR_hi", "DER_effect_verdict"]].round(3).to_string(index=False))

if __name__ == "__main__":
    main()