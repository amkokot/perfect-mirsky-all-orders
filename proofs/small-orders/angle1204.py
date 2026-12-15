"""Reuse the pinned angular program for order 12 (5,8)."""
import sys,subprocess,hashlib
from tempfile import TemporaryDirectory
from pathlib import Path
assert __debug__
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
import direct1197 as base
code,driver,_=base.sources(3)
for x,y in [('970,940,910,880,850,820,770,740,630,630','970,940,910,880,850,820,790,760,690,520'),('975,950,925,900,850,790,710,710,710','975,950,925,900,875,850,810,710,710'),('977,954,931,908,850,805,750,750','977,954,931,908,885,862,775,745')]:
    code=code.replace(x,y)
driver=driver.replace('[[2,11],[3,10],[4,9]]','[[2,11],[3,10],[4,9],[5,8],[6,7]]')
with TemporaryDirectory() as work:
    src=Path(work)/'angle.cpp'
    py=src.with_suffix('.py')
    src.write_text(code)
    py.write_text(driver)
    assert hashlib.sha256(src.read_bytes()).hexdigest()=="20870c6c68aaf7f2e3f9b71ea312b7828bc9ca2b38b568cc26e3cf9a54a6a8f7"
    assert hashlib.sha256(py.read_bytes()).hexdigest()=="af80ef6099c120c70594cfaccc14ae10d4d66cb0b4e4ce019a4a08a74cc06dba"
    print("pins pass",flush=True)
    if sys.argv[1:]==["angle"]:
        subprocess.run([sys.executable,'-I','-B',str(root/'check105.py'),str(py)],check=True)
        subprocess.run([sys.executable,'-I','-S','-B',str(py),'3','5'],check=True)
    else:assert sys.argv[1:]==['pins']
