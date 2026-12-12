"""Independent numerical cross-check; requires NumPy and SciPy, plus Node.js."""
from pathlib import Path
import json, subprocess
import numpy as np
from scipy import stats, linalg
from scipy.spatial.distance import cdist, pdist
root=Path(__file__).resolve().parents[1]
js="""const S=require('./stats.js');const c={n:350,p:5,groups:2,within:.75,between:.12,margin:'gamma'};const A=S.simulate(c,'block',.8,42).data,B=S.simulate(c,'ar',-.4,123).data,SA=S.summarize(A),SB=S.summarize(B),X=A.map(r=>r.slice(0,4)),y=A.map(r=>r[4]); console.log(JSON.stringify({A,B,SA,SB,ks:S.range(5).map(j=>S.ks(A.map(r=>r[j]),B.map(r=>r[j]))),mmd:S.mmd(A,B),angles:S.angles(SA.eig.vectors,SB.eig.vectors,2),rv:S.rv(SA.cov,SB.cov),frob:S.frob(SA.cov,SB.cov),fit:S.fit(X,y,'multiple',4),q:[.01,.1,.5,.9,.99].map(u=>[S.gammaQ(u),S.nbQ(u),S.normalQ(u)])}));"""
d=json.loads(subprocess.check_output(['node','-e',js],cwd=root,text=True)); A=np.array(d['A']);B=np.array(d['B']);C=np.cov(A,rowvar=False);D=np.cov(B,rowvar=False)
def ck(name,a,b,tol=1e-8):
    np.testing.assert_allclose(a,b,atol=tol,rtol=tol);print('PASS',name)
ck('Sample covariance',d['SA']['cov'],C);ck('Pearson correlation',d['SA']['cor'],np.corrcoef(A,rowvar=False));ck('Eigenvalues',d['SA']['eig']['values'],np.linalg.eigvalsh(C)[::-1]);ck('Frobenius distance',d['frob'],np.linalg.norm(C-D,'fro'));ck('RV coefficient',d['rv'],np.trace(C@D)/np.sqrt(np.trace(C@C)*np.trace(D@D)));ck('KS statistics',d['ks'],[stats.ks_2samp(A[:,i],B[:,i]).statistic for i in range(5)]);ck('Principal angles',np.sort(d['angles']),np.sort(np.degrees(linalg.subspace_angles(np.array(d['SA']['eig']['vectors'])[:,:2],np.array(d['SB']['eig']['vectors'])[:,:2]))));
Z=np.vstack((A[:200],B[:200]));Z=(Z-Z.mean(0))/Z.std(0);dist=np.sort(pdist(Z,'sqeuclidean'));dist=dist[dist>0];bw=dist[len(dist)//2];K=np.exp(-cdist(Z,Z,'sqeuclidean')/(2*bw));ck('MMD RBF bandwidth',d['mmd']['sigma'],np.sqrt(bw));ck('MMD biased estimate',d['mmd']['value'],np.sqrt(K[:200,:200].mean()+K[200:,200:].mean()-2*K[:200,200:].mean()));
beta=np.linalg.lstsq(np.column_stack([np.ones(len(A)),A[:,:4]]),A[:,4],rcond=None)[0];ck('OLS coefficients',[d['fit']['intercept'],*d['fit']['beta']],beta);u=np.array([.01,.1,.5,.9,.99]);q=np.array(d['q']);ck('Gamma quantiles',q[:,0],stats.gamma.ppf(u,2));ck('Negative binomial quantiles',q[:,1],stats.nbinom.ppf(u,5,.5));ck('Normal quantiles',q[:,2],stats.norm.ppf(u),3e-6)
