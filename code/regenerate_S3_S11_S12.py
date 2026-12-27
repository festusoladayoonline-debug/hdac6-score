import sys; sys.path.insert(0,'skl161')
import pandas as pd, numpy as np, itertools, time
from collections import defaultdict
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator, rdMMPA
RDLogger.DisableLog('rdApp.*')
O='sx/o/other_files_v4/'
h6=pd.read_csv(O+'hdac6_clean.csv'); h1=pd.read_csv(O+'hdac1_clean.csv')
p=h6.merge(h1,on='standard_smiles',suffixes=('_hdac6','_hdac1'))
print('paired',len(p))
old=pd.read_csv('/mnt/user-data/attachments/aca30381-f48f-5d71-b712-e37261b8f5f6/f2afb452-Table_S3_paired_hdac6_hdac1.csv')
print('old S3',len(old), 'same smiles set',set(old.standard_smiles)==set(p.standard_smiles), 'same values', np.allclose(old.sort_values('standard_smiles').pIC50_hdac6.values,p.sort_values('standard_smiles').pIC50_hdac6.values) if len(old)==len(p) else None)
p['selectivity_index']=p.pIC50_hdac6-p.pIC50_hdac1
p['active_hdac6']=(p.pIC50_hdac6>=6.0).astype(int)
p['selective']=(p.selectivity_index>=1.0-1e-9).astype(int)
p.to_csv('sup/Table_S3_paired_hdac6_hdac1_with_SI.csv',index=False)
print(p.selective.sum(), len(p))
# paired_features: drop rows with NaN partial charges
def ok(s):
    m=Chem.MolFromSmiles(s)
    if m is None: return False
    v=[Descriptors.MaxPartialCharge(m),Descriptors.MinPartialCharge(m),Descriptors.MaxAbsPartialCharge(m)]
    return not any(x is None or np.isnan(x) for x in v)
p['_ok']=p.standard_smiles.apply(ok)
pf=p[p._ok].drop(columns='_ok').reset_index(drop=True)
print('paired_features',len(pf),'selective',pf.selective.sum())
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=1024)
bits=np.array([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)).astype(bool) for s in pf.standard_smiles])
from sklearn.neighbors import NearestNeighbors
nn=NearestNeighbors(n_neighbors=2,metric='jaccard').fit(bits)
dist,idx=nn.kneighbors(bits)
sim=1-dist[:,1]; part=idx[:,1]
si=pf.selectivity_index.values
cl=pd.DataFrame({'compound_idx':np.arange(len(pf)),'partner_idx':part,'tanimoto_similarity':sim,'selectivity_index':si,'partner_selectivity_index':si[part]})
cl['delta_selectivity']=(cl.selectivity_index-cl.partner_selectivity_index).abs()
cl['smiles']=pf.standard_smiles.values; cl['partner_smiles']=pf.standard_smiles.values[part]
c=cl[cl.tanimoto_similarity>=0.85].copy()
c['k']=c.apply(lambda r: tuple(sorted([r.compound_idx,r.partner_idx])),axis=1)
c=c.drop_duplicates('k').drop(columns='k').sort_values('delta_selectivity',ascending=False)
print('cliffs',len(c),'median',c.delta_selectivity.median(),'max',c.delta_selectivity.max(),'top10',c.delta_selectivity.head(10).min(),c.delta_selectivity.head(10).max())
c.to_csv('sup/Table_S11_selectivity_cliff_pairs.csv',index=False)
# MMP
def frag(s):
    m=Chem.MolFromSmiles(s); out=[]
    if m is None: return out
    for _,fs in rdMMPA.FragmentMol(m,maxCuts=1,resultsAsMols=False):
        parts=fs.split('.')
        if len(parts)!=2: continue
        a,b=sorted(parts,key=len,reverse=True); out.append((a,b))
    return out
core=defaultdict(list)
for i,s in enumerate(pf.standard_smiles):
    for a,b in frag(s): core[a].append((i,b))
cores={k:v for k,v in core.items() if len(v)>=2}
rows=[]
for k,mem in cores.items():
    for (i1,r1),(i2,r2) in itertools.combinations(mem,2):
        if r1==r2: continue
        rows.append((k,r1,r2,pf.standard_smiles[i1],pf.standard_smiles[i2],si[i1],si[i2],si[i1]-si[i2]))
m=pd.DataFrame(rows,columns=['core','r_group_1','r_group_2','compound_1','compound_2','selectivity_index_1','selectivity_index_2','delta_selectivity'])
print('cores',len(cores),'transformations',len(m),'max |d|',m.delta_selectivity.abs().max())
m['abs_delta']=m.delta_selectivity.abs(); m=m.sort_values('abs_delta',ascending=False).drop(columns='abs_delta')
m.to_csv('sup/Table_S12_mmp_transformations.csv.gz',index=False,compression='gzip')
m.head(1000).to_csv('sup/Table_S12_mmp_top1000_by_abs_delta_SI.csv',index=False)
