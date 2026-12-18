# BreedBook Pro — web app + research API

This archive contains the static browser app **and** a separate Python research API. Replace the repository contents with this archive, preserving the root structure. The website continues to deploy to Cloudflare Workers Assets; the backend must be deployed separately to a Docker/Python host.

## 1. Deploy the website

1. Replace the files in the GitHub repository with the contents of this ZIP.
2. Commit and push. Cloudflare Workers Assets deploys `index.html` from the repository root using `wrangler.jsonc`.
3. Open the Genetics Lab tab. The Research API console is included, but it will not run until the backend has been deployed.

## 2. Deploy the research API

The `backend/` folder is a Dockerized FastAPI service.

```bash
cd backend
docker build -t breedbook-research-api .
docker run --rm -p 8000:8000 \
  -e BREEDBOOK_API_KEY='use-a-long-random-secret' \
  -e CORS_ORIGINS='https://YOUR-SITE.workers.dev' \
  breedbook-research-api
```

For production, deploy the Docker service on a host that supports Python containers, configure the same environment variables, enable HTTPS, and use the exact deployed website origin in `CORS_ORIGINS`. In the website's Genetics Lab tab, enter the API HTTPS URL and the same API key. `/health` checks service status and `/docs` provides interactive API documentation.

**Security:** Do not expose this API publicly without setting `BREEDBOOK_API_KEY`. The service does not yet provide user accounts, per-user authorization, persistent project storage, rate limiting, or audit logs. Do not send confidential germplasm/genotype data to a public instance.

## 3. Included browser modules

- Field Designs & Biometrics, Hybrid Breeding, ML/PCA, Layout Generator, Genetics Lab.
- Quantitative-genetics variance-component calculator, Hardy–Weinberg test, recombination/map distance, DNA sequence explorer.
- MET stability: Finlay–Wilkinson, AMMI IPCA1/IPCA2 and GGE PC1/PC2 on complete genotype × environment mean tables using unweighted SVD.
- Existing browser analysis and report export features retained.

## 4. Included research API

- `POST /v1/reml/blup`: univariate Gaussian REML with genotype as a random intercept and optional block fixed effects; returns variance components and genotype BLUP deviations.
- `POST /v1/genomic/gblup`: VanRaden genomic relationship matrix, REML variance components and single-trait GBLUP predictions; marker dosage 0/1/2.
- `POST /v1/gwas/scan`: single-marker OLS linear model or simplified P3D approximate MLM; reports effects, standard errors, p-values and Benjamini–Hochberg FDR.
- `backend/R/research_engine.R`: optional R implementations/examples using `SpATS`, `rrBLUP` and `sommer` for spatial analysis, marker-effect prediction and genomic mixed models. Install the R packages in a separate R environment; this script is not run by the Python container or static website.

## 5. Scientific boundaries — read before using results

- The browser AMMI/GGE implementation uses unweighted SVD of a complete genotype × environment mean table. It does not fit replication-level mixed models, provide standard errors or test AMMI terms; missing cells are not imputed.
- The browser genotype “shrinkage score” is not a BLUP. Use the server REML endpoint for its supported simple random-genotype model.
- The Python REML endpoint is **not** a universal mixed-model engine: no alpha-lattice, split-plot, spatial, pedigree, multi-trait or multi-environment covariance structures.
- Python GBLUP is single-trait with mean-imputed biallelic dosage, VanRaden K and intercept-only fixed effects. It does not supply family/year/location cross-validation.
- GWAS MLM is a simplified P3D approximation, not GAPIT, FarmCPU or BLINK. Add and justify population-structure covariates (e.g. PCs), perform marker/phenotype QC, inspect QQ/Manhattan plots and validate independently. The R file provides optional package-based starting points, not a turnkey validated SpATS/GWAS workflow.
- Existing ANOVA, split-plot, augmented-design, hybrid, selection-index and browser ML modules have not all been independently validated for every supported design and data condition. Do not treat the UI's full feature set as proof of research-grade validity.
- CSV/TSV and pasted tabular text are supported by the current browser importer; XLSX ingestion is not included.

The API and website are a working development baseline, not a certified statistical package. Validate each model against established software and reference datasets before thesis, publication, regulatory or breeding decisions.

## 6. Developer checks

From the repository root:

```bash
python -m pip install -r backend/requirements.txt
python -m pip install httpx pytest
pytest -q
```

Python syntax and the three API endpoints should be tested after any code changes. Browser-level testing across supported browsers is still required before public launch.
