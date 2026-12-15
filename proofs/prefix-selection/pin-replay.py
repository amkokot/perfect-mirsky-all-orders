"""Reproduce the 13-incidence group with only the conditional insertion and one checked rectangle."""
from fractions import Fraction as Q
import hashlib
import importlib.util
from pathlib import Path
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parent

def main():
    spec=importlib.util.spec_from_file_location('pm_chord_guard',ROOT/'guard1421.py')
    guard=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(guard)
    assert __debug__ and guard.test(16,Q('14.35'),Q('1.16'),Q('1.032'),0,Q('.096'))
    data=(ROOT/'prefix1421.cpp').read_bytes()
    assert hashlib.sha256(data).hexdigest()=='9c082196198c830f7be420cd7b5ce89a06f8a65a780f8fcd82d73e256ab355dd'
    s=data.decode()
    inserts=[
        ('                 if(h<=39)for(const auto& row:extra)', '''                 if(h==16 && V<=1160*m && Z<=1032*m && R>=14350*m &&
                    w>=16*(1800*m+up(225*m,res.V)*h))return true;
'''),
        ('            I z=hist.back()', (ROOT/'pin-simple.inc').read_text()),
        ('            if(h==d && h<n && other<F)', '            if(pinned<F){cap=min(cap,pinned);excluded=true;}\n'),
    ]
    for anchor,extra in inserts:
        assert s.count(anchor)==1
        s=s.replace(anchor,extra+anchor)
    with tempfile.TemporaryDirectory() as t:
        src=Path(t)/'check.cpp';exe=Path(t)/'check'
        src.write_text(s)
        subprocess.run(['g++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',str(src),'-o',str(exe)],check=True)
        out=subprocess.check_output([exe],input='31 16 19\n',text=True)
        assert out.splitlines()==['TOTAL 1 1 83 81'],out
    print('PASS (16,19) at orders 19 through 31')

if __name__=='__main__':
    main()
