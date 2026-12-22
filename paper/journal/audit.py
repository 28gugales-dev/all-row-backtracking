"""Replay archived angles without importing the study scorer or optimiser."""
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
def require(ok, message):
    if not ok:
        raise ValueError(message)

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(path):
    return json.loads(path.read_text())

def replay(a, name, width, albedo, cells):
    # Reverse afternoon columns so casters always precede their targets.
    psi, zen, az, dni, dhi, ghi = [a[k][:,None] for k in
        ('psza','apparent_zenith','azimuth','dni','dhi','ghi')]
    west = psi > 0
    def ordered(x):
        return np.where(west,x[:,::-1],x)
    th = np.deg2rad(ordered(a[name]))
    psi, zen, az = map(np.deg2rad,(psi,zen,az))
    beam = dni*np.maximum(0,np.cos(zen)*np.cos(th)-np.sin(zen)*np.sin(az)*np.sin(th))
    diffuse = (dhi*(1+np.cos(th))+albedo*ghi*(1-np.cos(th)))/2
    c = ordered(a['u']*np.cos(psi)-a['z']*np.sin(psi))
    h = width/2*np.abs(np.cos(th-psi))
    l,r = c-h,c+h
    f,near,first = [np.zeros_like(c) for _ in range(3)]
    for i in range(1,c.shape[1]):
        lo,hi = l[:,i:i+1],r[:,i:i+1]
        denom = np.where(hi-lo<1e-12,np.inf,hi-lo)
        x,y = np.maximum(l[:,:i],lo), np.minimum(r[:,:i],hi)
        near[:,i] = np.maximum(0,x[:,-1]*-1+y[:,-1])/denom[:,0]
        idx = np.argsort(x,axis=1)
        x,y = [np.take_along_axis(t,idx,axis=1) for t in (x,y)]
        x[:,1:] = np.maximum(x[:,1:],np.maximum.accumulate(y,axis=1)[:,:-1])
        f[:,i] = np.maximum(y-x,0).sum(1)/denom[:,0]
        first[:,i] = np.maximum(np.minimum(y,c[:,i:i+1])-x,0).sum(1)/denom[:,0]
    half = lambda d: np.clip(1-cells*d,0,1)
    def score(x,b):
        return (diffuse+beam*(half(b)+half(x-b))/2).sum(1)
    return score(f,np.minimum(f,.5)), score(f,first), score(near,np.minimum(near,.5))

def run(settings):
    rows=[]
    for group in ('replication','plants'):
        folder=ROOT/'journal-runs'/group
        m=read(folder/'manifest.json')
        require(m==read(ROOT/f'docs/journal/manifest_{group}.json'),group)
        for case in m['cases']:
            key=case['key']
            rec=read(folder/(key+'.json'))
            path=folder/(key+'.npz')
            require(rec['case']==case and digest(path)==rec['archive_sha256'],key)
            row=dict(key=key)
            with np.load(path,allow_pickle=False) as a:
                require(a['hours']==1 and len(set(a['time']))==rec['samples'],key)
                require(np.allclose(np.diff(a['u']),settings['pitch']),key)
                powers={}
                for k,e in rec['energy'].items():
                    require(a[k].shape==(rec['samples'],10) and np.abs(a[k]).max()<=60.0001,key)
                    p,b,q=replay(a,k,settings['width'],settings['albedo'],settings['cells'])
                    np.testing.assert_allclose(p.sum(),e,rtol=1e-10,atol=0,err_msg=key+' '+k)
                    powers[k]=p
                    row[k]=b.sum()
                    if k in ('reach1','full','hybrid'):
                        row[k+'_optimism']=q.sum()-p.sum()
                np.testing.assert_allclose(powers['hybrid'],np.maximum(powers['uniform'],powers['repo_lp']),rtol=1e-10)
                delta=powers['full']-powers['hybrid']
                row.update(positive=delta.clip(min=0).sum(),negative=delta.clip(max=0).sum())
            rows.append(row)
        print('Replayed',group,len(m['cases']),flush=True)
    pd.DataFrame(rows).to_csv(HERE/'replay.csv',index=False)

if __name__=='__main__':
    run(read(HERE/'settings.json'))
