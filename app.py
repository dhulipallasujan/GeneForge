"""BreedBook Pro statistical API. Numerical routines are explicit and return diagnostics."""
from __future__ import annotations
import os
import hmac
from typing import Optional
import numpy as np
from fastapi import FastAPI, HTTPException, Request
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel, Field
from scipy.optimize import minimize
from scipy.stats import chi2, norm, t

APP_VERSION = "0.1.0"
app = FastAPI(title="BreedBook Pro Research API", version=APP_VERSION,
              description="Experimental quantitative-genetics API. Validate assumptions before publication use.")
origins = os.getenv("CORS_ORIGINS", "*").split(",")
app.add_middleware(CORSMiddleware, allow_origins=origins, allow_credentials=False,
                   allow_methods=["GET", "POST"], allow_headers=["*"])

class MixedModelRequest(BaseModel):
    y: list[float]
    genotype: list[str]
    block: Optional[list[str]] = None

class GBLUPRequest(BaseModel):
    y: list[Optional[float]]
    genotype_ids: list[str]
    markers: list[list[Optional[float]]] = Field(description="Individuals x markers; dosage 0/1/2; missing calls may be null")
    fixed_covariates: Optional[list[list[float]]] = None

class GWASRequest(BaseModel):
    y: list[float]
    markers: list[list[Optional[float]]] = Field(description="Individuals x markers; dosage 0/1/2; missing calls may be null")
    covariates: Optional[list[list[float]]] = None
    marker_names: Optional[list[str]] = None
    method: str = "mlm"

class HealthResponse(BaseModel):
    status: str
    version: str

@app.middleware("http")
async def optional_api_key(request: Request, call_next):
    required = os.getenv("BREEDBOOK_API_KEY", "").strip()
    if required and request.url.path.startswith("/v1/"):
        supplied = request.headers.get("x-api-key", "")
        if not hmac.compare_digest(supplied, required):
            from fastapi.responses import JSONResponse
            return JSONResponse(status_code=401, content={"detail": "Valid X-API-Key header required"})
    return await call_next(request)

@app.get("/health", response_model=HealthResponse)
def health():
    return {"status": "ok", "version": APP_VERSION}

def _arr(x, name):
    a = np.asarray(x, dtype=float)
    if a.ndim != 1 or not np.all(np.isfinite(a)):
        raise HTTPException(422, f"{name} must be a finite one-dimensional numeric vector")
    return a

def _design(labels):
    vals = list(dict.fromkeys(labels))
    return np.column_stack([(np.asarray(labels) == v).astype(float) for v in vals]), vals

def _reml(y, X, Z, K=None):
    """REML for y=Xb+Zu+e, u~N(0,sig_g2*K), e~N(0,sig_e2*I)."""
    n, p = X.shape
    if n <= p or np.linalg.matrix_rank(X) < p:
        raise HTTPException(422, "Fixed-effect design is rank deficient or has no residual degrees of freedom")
    K = np.eye(Z.shape[1]) if K is None else np.asarray(K, float)
    A = Z @ K @ Z.T
    I = np.eye(n)
    scale = max(float(np.var(y)), 1e-8)
    def objective(logv):
        vg, ve = np.exp(logv)
        V = vg * A + ve * I
        try:
            L = np.linalg.cholesky(V)
            Vi = np.linalg.solve(L.T, np.linalg.solve(L, I))
            XtViX = X.T @ Vi @ X
            sign, logdet_x = np.linalg.slogdet(XtViX)
            if sign <= 0: return 1e100
            signv, logdet_v = np.linalg.slogdet(V)
            if signv <= 0: return 1e100
            beta = np.linalg.solve(XtViX, X.T @ Vi @ y)
            r = y - X @ beta
            return .5 * (logdet_v + logdet_x + r @ Vi @ r + (n-p)*np.log(2*np.pi))
        except np.linalg.LinAlgError:
            return 1e100
    opt = minimize(objective, np.log([scale*.3, scale*.7]), method="L-BFGS-B",
                   bounds=[(np.log(scale*1e-8), np.log(scale*1e4))]*2)
    if not opt.success and not np.isfinite(opt.fun):
        raise HTTPException(422, "REML optimisation failed; inspect design and data")
    vg, ve = np.exp(opt.x)
    V = vg*A + ve*I
    Vi = np.linalg.inv(V)
    C = np.linalg.inv(X.T @ Vi @ X)
    beta = C @ X.T @ Vi @ y
    resid = y-X@beta
    u = vg * K @ Z.T @ Vi @ resid
    return {"vg": float(vg), "ve": float(ve), "beta": beta, "u": u,
            "h2": float(vg/(vg+ve)), "converged": bool(opt.success),
            "objective": float(opt.fun), "iterations": int(opt.nit)}

@app.post("/v1/reml/blup")
def reml_blup(req: MixedModelRequest):
    y = _arr(req.y, "y")
    if len(y) != len(req.genotype) or len(y) < 4:
        raise HTTPException(422, "y and genotype must have equal length (at least 4 observations)")
    if req.block is not None and len(req.block) != len(y):
        raise HTTPException(422, "block must have the same length as y")
    Z, levels = _design(req.genotype)
    X = np.ones((len(y), 1))
    if req.block is not None:
        B, _ = _design(req.block)
        if B.shape[1] > 1: X = np.column_stack([X, B[:, 1:]])
    fit = _reml(y, X, Z)
    return {"method": "univariate Gaussian REML; genotype random intercept; block fixed if supplied",
            "variance_components": {"genotypic": fit["vg"], "residual": fit["ve"]},
            "broad_sense_h2_plot_basis": fit["h2"],
            "fixed_effects": {"intercept_and_block_contrasts": fit["beta"].tolist()},
            "genotype_blup_deviations": {g: float(v) for g,v in zip(levels,fit["u"])},
            "diagnostics": {"converged": fit["converged"], "iterations": fit["iterations"], "REML_objective": fit["objective"]},
            "warning": "Single-trait Gaussian model. The reported variance ratio is plot-level; convert to entry-mean heritability only using the correct design-specific variance formula. Not suitable for alpha-lattice, split-plot, spatial or multi-environment data without extending the model."}

@app.post("/v1/genomic/gblup")
def gblup(req: GBLUPRequest):
    y = np.asarray([np.nan if v is None else v for v in req.y], float)
    M = np.asarray(req.markers, dtype=float)
    n = len(y)
    if M.ndim != 2 or M.shape[0] != n or len(req.genotype_ids) != n or n < 5:
        raise HTTPException(422, "y, genotype_ids and marker rows must have equal length; at least 5 individuals required")
    if np.any((M[np.isfinite(M)] < 0) | (M[np.isfinite(M)] > 2)):
        raise HTTPException(422, "Marker dosage must be 0, 1 or 2")
    # Mean-impute marker calls, remove monomorphic loci, standardise and VanRaden K.
    means = np.nanmean(M, axis=0)
    keep = np.isfinite(means) & (means > 1e-8) & (means < 2-1e-8)
    if keep.sum() < 2: raise HTTPException(422, "At least two polymorphic markers are required")
    M = M[:, keep]; means = means[keep]
    inds = np.where(~np.isfinite(M)); M[inds] = np.take(means, inds[1])
    p = means/2
    W = M - 2*p
    denom = 2*np.sum(p*(1-p))
    K = W @ W.T / denom
    obs = np.isfinite(y)
    if obs.sum() < 4: raise HTTPException(422, "At least four phenotype records are required")
    # Fit variance components on phenotyped individuals, then predict all individuals.
    Koo = K[np.ix_(obs,obs)]
    yo = y[obs]
    Xo = np.ones((obs.sum(),1))
    # covariance model with individual-level K; identity incidence.
    fit = _reml(yo, Xo, np.eye(obs.sum()), K=Koo)
    vg, ve = fit['vg'], fit['ve']
    V = vg*Koo + ve*np.eye(obs.sum())
    alpha = np.linalg.solve(V, yo - np.mean(yo))
    pred = np.mean(yo) + vg*K[:,obs] @ alpha
    return {"method": "VanRaden genomic relationship matrix + Gaussian GBLUP (REML variance components)",
            "n_individuals": n, "n_markers_input": int(np.asarray(req.markers).shape[1]), "n_markers_used": int(keep.sum()),
            "variance_components": {"genomic": float(vg), "residual": float(ve)},
            "genomic_h2": float(vg/(vg+ve)),
            "predictions": [{"genotype": g, "phenotype": None if not np.isfinite(y[i]) else float(y[i]), "GEBV": float(pred[i])} for i,g in enumerate(req.genotype_ids)],
            "diagnostics": {"relationship_matrix_min_eigenvalue": float(np.linalg.eigvalsh(K).min()), "reml_converged": fit['converged']},
            "warning": "Basic single-trait GBLUP with mean-imputed biallelic dosage and intercept-only fixed effects. Check population structure, marker QC, connectedness, duplicate IDs and validation by family/location/year. No multi-trait or G×E model."}

@app.post("/v1/gwas/scan")
def gwas(req: GWASRequest):
    y = _arr(req.y, "y")
    M = np.asarray(req.markers, dtype=float)
    n = len(y)
    if M.ndim != 2 or M.shape[0] != n or n < 8: raise HTTPException(422, "Marker matrix must have n rows matching y; at least 8 samples required")
    if np.any((M[np.isfinite(M)] < 0) | (M[np.isfinite(M)] > 2)): raise HTTPException(422, "Dosage must be 0, 1 or 2")
    C = np.ones((n,1)) if req.covariates is None else np.column_stack([np.ones(n), np.asarray(req.covariates,float)])
    if C.ndim != 2 or C.shape[0] != n or np.linalg.matrix_rank(C) < C.shape[1]: raise HTTPException(422, "Covariates have invalid dimensions or are rank deficient")
    if req.method.lower() not in ("lm", "mlm"): raise HTTPException(422, "method must be 'lm' or 'mlm'")
    # LM is exact ordinary least squares. MLM uses a kinship covariance from all markers (P3D/null-model approximation).
    K = None
    if req.method.lower() == 'mlm':
        means = np.nanmean(M,axis=0); good = np.isfinite(means)&(means>1e-8)&(means<2-1e-8)
        if good.sum()<2: raise HTTPException(422, "MLM requires at least two polymorphic markers")
        Xg=M[:,good]; ix=np.where(~np.isfinite(Xg)); Xg[ix]=np.take(means[good],ix[1]); p=means[good]/2
        W=Xg-2*p; K=W@W.T/(2*np.sum(p*(1-p)))
        # Estimate null covariance components using eigen-independent random individual effect.
        fit=_reml(y,C,np.eye(n),K=K); V=fit['vg']*K+fit['ve']*np.eye(n); Vi=np.linalg.inv(V)
        df=n-C.shape[1]-1
    else:
        Vi=np.eye(n); df=n-C.shape[1]-1
    names=req.marker_names or [f"SNP_{i+1}" for i in range(M.shape[1])]
    if len(names)!=M.shape[1]: raise HTTPException(422,"marker_names length must match marker count")
    out=[]
    for j in range(M.shape[1]):
        x=M[:,j].copy(); ok=np.isfinite(x)
        if ok.sum()<8 or len(np.unique(x[ok]))<2: continue
        # complete-case per marker to avoid implicit phenotype imputation
        yy=y[ok]; cc=C[ok]; xx=x[ok]
        if req.method.lower()=='mlm':
            v=V[np.ix_(ok,ok)]; vi=np.linalg.inv(v)
        else: vi=np.eye(len(yy))
        X=np.column_stack([cc,xx])
        if np.linalg.matrix_rank(X)<X.shape[1]: continue
        cov=np.linalg.inv(X.T@vi@X); beta=cov@(X.T@vi@yy); resid=yy-X@beta
        sigma2=float(resid@vi@resid/(len(yy)-X.shape[1])); se=float(np.sqrt(max(0,sigma2*cov[-1,-1])))
        if se==0: continue
        stat=float(beta[-1]/se); pv=float(2*t.sf(abs(stat),len(yy)-X.shape[1]))
        out.append({"marker":names[j],"n":int(len(yy)),"allele_dosage_effect":float(beta[-1]),"SE":se,"t":stat,"p_value":pv})
    if not out: raise HTTPException(422,"No polymorphic markers could be tested")
    out.sort(key=lambda z:z['p_value'])
    m=len(out); running=1.0; qvals=[1.0]*m
    for i in range(m-1,-1,-1): running=min(running,out[i]['p_value']*m/(i+1)); qvals[i]=min(1.0,running)
    for i,row in enumerate(out): row['BH_FDR']=qvals[i]
    return {"method": "single-marker " + ("P3D approximate MLM" if req.method.lower()=='mlm' else "OLS LM"),
            "n_samples":n,"n_markers_tested":m,"results":out,
            "warning":"Exploratory association scan. MLM uses a whole-marker VanRaden kinship and null-model variance components; it is a simplified P3D implementation, not GAPIT/FarmCPU/BLINK. Requires population-structure covariates (e.g. PCs), marker QC, phenotype QC, relatedness checks, QQ/Manhattan diagnostics and independent replication. BH-FDR is provided; no genomic-control correction."}
