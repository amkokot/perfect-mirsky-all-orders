"""Replay the groups settled by the stochastic vertex-count insertion."""
import hashlib
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
BASE = '9c082196198c830f7be420cd7b5ce89a06f8a65a780f8fcd82d73e256ab355dd'

def main():
    source = (ROOT / 'prefix1421.cpp').read_bytes()
    assert hashlib.sha256(source).hexdigest() == BASE
    source = source.decode()
    for anchor in ('struct Result', '    start+=shift;'):
        assert source.count(anchor) == 1
    source = source.replace('struct Result', (ROOT / 'vertex1426.inc').read_text() + 'struct Result')
    source = source.replace('    start+=shift;', '    start=vertex_floor(n,d,e,p,ii,jj,den,E,start);\n    start+=shift;')
    rows = [tuple(map(int, row.split())) for row in (ROOT / 'vertex1426-pass.txt').read_text().splitlines()]
    older = {tuple(map(int, row.split()[:3])) for row in (ROOT / 'open1421.txt').read_text().splitlines() if row.strip() and row.split()[0].isdigit()}
    keys = {(n,d,e) for n,d,e,_,_ in rows}
    assert __debug__ and len(keys) == len(rows) == 14 and keys <= older
    with tempfile.TemporaryDirectory() as folder:
        cpp = Path(folder) / 'kernel.cpp'
        exe = Path(folder) / 'kernel'
        cpp.write_text(source)
        subprocess.run(['g++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',str(cpp),'-o',str(exe)],check=True)
        for n,d,e,leaves,fine in rows:
            out = subprocess.check_output([exe],input=f'{n} {d} {e}\n',text=True)
            assert out.splitlines() == [f'TOTAL 1 1 {leaves} {fine}'], (n,d,e,out)
    incidence = sum(1 for n,d,e in keys for j in range(7,n+1) if j>=e and j//d==n//d and j<d+e)
    assert incidence == 56
    print(f'PASS {len(rows)} groups, {incidence} incidences')

if __name__ == '__main__':
    main()
