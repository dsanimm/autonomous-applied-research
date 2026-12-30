"""Run with python -I -X utf8 -B fresh.py <archive-dir> [category ...]."""
import datetime as dt
import hashlib
import io
import itertools
from pathlib import Path
import sys
import zipfile
import numpy as np

HERE = Path(__file__).resolve().parent
CATS = "wana_csv wber wbjc wcer wche wcig wcoo wcso wfec wfre wfrj wgro wsdr wsha wsna wsoa wtbr wtpa wtti".split()
BASE = 'https://www.chicagobooth.edu/-/media/enterprise/centers/kilts/datasets/dominicks-dataset/movement_csv-files/'
DATES = [dt.date(1989, 9, 14) + dt.timedelta(days=7*(w-1)+3) for w in range(1000)]
MONTH = np.array([d.year*12+d.month-1 for d in DATES])


def aggregate(f):
    header = [x.strip().strip('"').upper() for x in f.readline().split(',')]
    use = [header.index(x) for x in 'UPC WEEK MOVE QTY PRICE OK'.split()]
    parts = []
    rows = kept = 0
    while lines := list(itertools.islice(f, 200000)):
        rows += len(lines)
        try:
            a = np.loadtxt(lines, delimiter=',', usecols=use, ndmin=2, comments=None)
        except ValueError:
            def number(x):
                return float(x) if x.strip() else np.nan
            a = np.loadtxt(lines, delimiter=',', usecols=use, ndmin=2,
                           converters=number, comments=None)
        a = a[np.isfinite(a).all(1) & (a[:,5]==1) & (a[:,2:5]>0).all(1)]
        kept += len(a)
        u, w, q, pack, price, _ = a.T
        assert ((w>=1) & (w<1000) & (w==w.astype(int)) & (u==u.astype(np.int64))).all()
        key = u.astype(np.int64)*100 + (MONTH[w.astype(int)]-MONTH[1])
        assert (MONTH[w.astype(int)]-MONTH[1] < 100).all()
        k, i = np.unique(key, return_inverse=True)
        parts.append((k, np.bincount(i,price*q/pack), np.bincount(i,q)))
    keys, val, qty = map(np.concatenate, zip(*parts))
    months, m = np.unique(keys%100+MONTH[1], return_inverse=True)
    upcs, j = np.unique(keys//100, return_inverse=True)
    V = np.zeros((len(months),len(upcs)))
    Q = V.copy()
    np.add.at(V,(m,j),val)
    np.add.at(Q,(m,j),qty)
    return dict(V=V,Q=Q,months=months,rows=rows,kept=kept)


def fixture():
    z = aggregate(io.StringIO("UPC,WEEK,MOVE,QTY,PRICE,OK\n1,1,4,2,3,1\n1,2,1,1,2,1\n"
                             "2,4,2,1,4,1\n2,1,1,,2,1\n1,1,5,1,1,0\n2,2,0,1,2,1\n"))
    assert z['kept']==3 and z['months'].tolist()==[1989*12+8,1989*12+9]
    assert z['V'].tolist()==[[8,0],[0,8]] and z['Q'].tolist()==[[5,0],[0,2]]


if __name__ == '__main__':
    fixture()
    root = Path(sys.argv[1])
    for c in sys.argv[2:] or CATS:
        assert c in CATS
        path = root/(c+'.zip')
        with zipfile.ZipFile(path) as archive:
            name, = [n for n in archive.namelist() if n.lower().endswith('.csv')]
            with io.TextIOWrapper(archive.open(name),encoding='latin-1') as f:
                z = aggregate(f)
        with path.open('rb') as f:
            sha = hashlib.file_digest(f,'sha256').hexdigest()
        np.savez_compressed(root/(c+'.npz'), **z, sha256=sha)
        print(c, z['rows'], z['kept'], z['V'].shape, flush=True)
