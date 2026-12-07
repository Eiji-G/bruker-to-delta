"""Experimental 1D proton Bruker to NMRPipe converter for Delta."""
import argparse, re, zipfile, json
from pathlib import Path
import numpy as np

def params(raw):
    return dict(re.findall(r'^##\$(\w+)=\s*([^\r\n]+)',raw.decode('latin1'),re.M))

def convert(fid, p, reference=None):
    if p['NUC1'].strip('<> ') not in ('1H','H1') or int(p['AQ_mod']) not in (1,3):
        raise ValueError('Only complex 1D proton FID supported')
    endian={0:'<',1:'>'}[int(p['BYTORDA'])]; dtype={0:'i4',2:'f8'}[int(p['DTYPA'])]
    td=int(p['TD']); raw=np.frombuffer(fid,dtype=endian+dtype)
    if td%2 or len(raw)<td: raise ValueError('Invalid TD or truncated FID')
    c=raw[:td:2].astype(float)+1j*raw[1:td:2].astype(float)
    delay=float(p['GRPDLY'])
    if not np.isfinite(delay) or delay<0 or not delay.is_integer():
        raise ValueError('Only explicit nonnegative integer GRPDLY is supported')
    # Reproduce the Delta-tested integer-delay conversion; no conjugation.
    start=int(delay); stop=len(c)-2 if start else len(c)
    c=c[start:stop]; n=len(c)
    if n<2 or not np.isfinite(c).all() or not np.any(c): raise ValueError('Invalid FID')
    sw=float(p['SW_h']); obs=float(reference[1]['SF']) if reference is not None else float(p['SFO1']); car=float(p['O1'])/obs
    if not np.isfinite([sw,obs,car]).all() or sw<=0 or obs<=0: raise ValueError('Invalid spectral parameters')
    qc={'points':n,'group_delay':delay,'sw_hz':sw,'obs_mhz':obs,'orientation':'not independently verified','reference':'manual in Delta'}
    if reference is not None:
        r, pr=reference; si=int(pr['SI']); dt={0:'i4',2:'f8'}[int(pr['DTYPP'])]; bo={0:'<',1:'>'}[int(pr['BYTORDP'])]
        ref=np.frombuffer(r,dtype=bo+dt)[:si].astype(float)
        if len(ref)!=si or si<n: raise ValueError('Unsupported processed reference layout')
        f=np.abs(np.fft.fftshift(np.fft.ifft(c,n=si)))
        scores=[float(np.corrcoef(f,ref)[0,1]),float(np.corrcoef(f[::-1],ref)[0,1])]
        qc['direction_correlations']=scores
        if not np.isfinite(scores).all() or scores[0]<0.5 or scores[0]-scores[1]<0.1: raise ValueError('Orientation QC failed; no output')
        qc['orientation']='passed against Bruker processed spectrum'
    h=np.zeros(512,dtype='<f4'); h.view('<u4')[1]=0xeeeeeeee
    fields={2:2.345,9:1,24:2,25:1,26:3,27:4,51:1,54:1,55:1,66:car,79:n//2+1,95:n,97:n,99:n,100:sw,101:car*obs-sw/2+sw/n,119:obs,219:1,386:n,399:1,442:1}
    for i,v in fields.items(): h[i]=v
    h.view('u1')[64:72]=np.frombuffer(b'1H\0\0\0\0\0\0',dtype='u1')
    data=np.concatenate((c.real,c.imag)).astype('<f4');
    if not np.isfinite(data).all(): raise ValueError('float32 overflow')
    return h.tobytes()+data.tobytes(),qc

def run(source,out):
    out.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(source) as z:
        names=set(z.namelist()); roots=sorted(x[:-3] for x in names if x.endswith('/fid') and x[:-3]+'acqus' in names)
        if 'fid' in names and 'acqus' in names: roots.insert(0,'')
        if not roots: raise ValueError('No Bruker FID found')
        for i,root in enumerate(roots,1):
            if root+'ser' in names or root+'acqu2s' in names: raise ValueError('Multidimensional data unsupported')
            p=params(z.read(root+'acqus')); refs=sorted(x for x in names if x.startswith(root+'pdata/') and x.endswith('/1r') and x[:-2]+'procs' in names)
            ref=(z.read(refs[0]),params(z.read(refs[0][:-2]+'procs'))) if refs else None
            if ref is None: raise ValueError('Processed reference required for orientation QC')
            b,q=convert(z.read(root+'fid'),p,ref); dest=out/f'sample_{i:03}.fid'; dest.write_bytes(b); dest.with_suffix('.json').write_text(json.dumps(q,indent=2))
            assert len(dest.read_bytes())==2048+8*q['points']

if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('zip',type=Path); ap.add_argument('output',type=Path); a=ap.parse_args(); run(a.zip,a.output)
