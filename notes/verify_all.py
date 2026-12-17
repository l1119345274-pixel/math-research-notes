"""Replay the finite parts, offline by default. Mathematical deductions are in the 20 notes."""
import argparse
from importlib import metadata
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib, os, platform, shutil, subprocess, sys, time
HERE=Path(__file__).resolve().parent
def run(*argv, **kwargs):
    return subprocess.run([str(v) for v in argv],cwd=HERE,check=True,**kwargs)
def py(script,*args):
    print('\n--',Path(script).name,flush=True)
    run(sys.executable,'-B','-u',script,*args)
def main():
    if not __debug__:
        raise RuntimeError('Do not use python -O or PYTHONOPTIMIZE')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--quick',action='store_true',help='omit full 039 base replay, large convolutions and the 18-site spectral computation')
    ap.add_argument('--upstream',action='store_true',help='also rerun Du verification for 039 (several minutes)')
    ap.add_argument('--download',action='store_true',help='fetch missing 061/063 inputs from pinned sources')
    ap.add_argument('--hash',action='store_true',help='check archive file integrity before replay')
    a=ap.parse_args()
    start=time.monotonic()
    print('Python',platform.python_version(),platform.system(),platform.machine(),'mode', 'quick' if a.quick else 'normal',flush=True)
    for mod in ['python-flint','numpy','scipy']:
        print(mod,metadata.version(mod),flush=True)
    if a.hash:
        for line in (HERE/'SHA256SUMS').read_text().splitlines():
            h,path=line.split('  ',1)
            with (HERE/path).open('rb') as f:
                assert hashlib.file_digest(f,'sha256').hexdigest()==h, path
        print('Hash manifest OK',flush=True)
    py('structural_checks.py')
    py('020_comb.py')
    py('003_checks.py')
    py('055_verify.py')
    py('055_independent.py')
    for name in ['097','004','038','039','040','045','062','069']:
        py(name+'_verify.py')
    py('039_bridge.py')
    py('045_signal.py')
    if not a.quick:
        py('039_sonny/verify.py','039_sonny/cert_93a.json','--backend','arb','--controls')
    with TemporaryDirectory() as folder:
        tmp=Path(folder).resolve()
        for q in ['022','100']:
            print('\n--',q,'full count polynomial',flush=True)
            exe=tmp/(q+'_count')
            run('c++','-O3','-std=c++17',q+'_count.cpp','-o',exe)
            data=run(exe,stdout=subprocess.PIPE).stdout
            assert data==(HERE/(q+'_counts.txt')).read_bytes()
            print('All coefficients match',flush=True)
        py('ramsey_verify.py')
        py('076_cover.py')
        py('076_intersections.py')
        py('076_upper.py')
        py('076_direct.py')
        if not a.quick:
            py('convolution_verify.py', *(['--download'] if a.download else []))
            run('c++','-O3','-std=c++17','-shared','-fPIC','076_gram.cpp','-o',tmp/'076_gram.so')
            shutil.copyfile(HERE/'076_verify.py',tmp/'076_verify.py')
            py(tmp/'076_verify.py')
            run('c++','-O3','-std=c++17','-shared','-fPIC','076_strong.cpp','-o',tmp/'076_strong.so')
            shutil.copyfile(HERE/'076_extended.py',tmp/'076_extended.py')
            py(tmp/'076_extended.py')
    if a.upstream:
        py('039_upstream/verify_c93a.py','039_Du.json','--bck','039_BCK.json','--workers','3')
    print('\nPASS. All selected arithmetic and certificate checks completed in %.2f seconds.'%(time.monotonic()-start))
    print('Scope: selected finite computations only. See each note for hypotheses and analytic proof.')
if __name__=='__main__': main()
