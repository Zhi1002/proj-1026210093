"""Check the local snapshot. Pass an upstream CSV path to verify all selected values."""
import csv, hashlib, sys
from pathlib import Path
from itertools import zip_longest
sha='68360e3408ac0be2729da9a4acf4d9744bacfdf5'
snapshot='157cdacb728641d31e2a9b8b56e242f94f9d5aefd663ac3195ce767551719c84'
p=Path(__file__).parent/'data'/'traits.csv'
assert hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest()==snapshot
print('Local snapshot SHA-256 verified (LF).')
if len(sys.argv)>1:
    path=Path(sys.argv[1])
    data=path.read_bytes()
    blob=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
    print('Upstream blob:',blob)
    with path.open(encoding='utf-8-sig',newline='') as a, p.open(encoding='utf-8',newline='') as b:
        A,B=csv.DictReader(a),csv.DictReader(b)
        for i,(s,t) in enumerate(zip_longest(A,B),1):
            assert s and t and all(s[k]==v for k,v in t.items()),f'Difference at record {i}'
        print(i,'records match across all selected fields.')
    if blob!=sha:
        print('Upstream file hash differs. Check version and line endings.')
