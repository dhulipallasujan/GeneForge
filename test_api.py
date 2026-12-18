import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fastapi.testclient import TestClient
from backend.app import app

client = TestClient(app)

def test_health():
    assert client.get('/health').status_code == 200

def test_reml_returns_genotype_blups():
    r = client.post('/v1/reml/blup', json={'y':[10.1,11.0,9.8,12.2,11.7,12.5], 'genotype':['G1','G1','G2','G2','G3','G3'], 'block':['B1','B2','B1','B2','B1','B2']})
    assert r.status_code == 200
    body = r.json()
    assert body['diagnostics']['converged']
    assert set(body['genotype_blup_deviations']) == {'G1','G2','G3'}

def test_gblup_returns_predictions():
    r = client.post('/v1/genomic/gblup', json={'y':[10.1,11.0,9.8,12.2,11.7], 'genotype_ids':['G1','G2','G3','G4','G5'], 'markers':[[0,1,2],[1,1,0],[2,0,1],[0,2,1],[1,0,2]]})
    assert r.status_code == 200
    assert len(r.json()['predictions']) == 5

def test_gwas_returns_adjusted_results():
    r = client.post('/v1/gwas/scan', json={'y':[10.1,11.0,9.8,12.2,11.7,10.8,11.3,9.9], 'markers':[[0,1],[1,1],[2,0],[0,2],[1,0],[2,1],[0,0],[1,2]], 'marker_names':['SNP_1','SNP_2'],'method':'lm'})
    assert r.status_code == 200
    assert len(r.json()['results']) == 2
    assert all('BH_FDR' in x for x in r.json()['results'])
