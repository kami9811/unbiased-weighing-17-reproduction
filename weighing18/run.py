"""Run in a temporary directory. No online access, installation or persistent outputs."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import os,sys,shutil
here=Path(__file__).resolve().parent
py=[sys.executable,'-B']
cxx=[os.environ.get('CXX','c++'),'-std=c++17','-O3']
def execute(args,output=None,source=None):
    print('+',' '.join(args),flush=True)
    with open(source or os.devnull,'rb') as inp:
        if output:
            with open(output,'wb') as out:run(args,check=True,stdin=inp,stdout=out)
        else:run(args,check=True,stdin=inp)
def verify():
    execute(py+['generate8.py'])
    execute(py+['verify_lower.py','lower18-8.txt'])
    execute(py+['prepare.py','18.magma'],'prep.log')
    print(Path('prep.log').read_text().strip())
    for suffix,src in [('5','groups.txt'),('4','quartets.txt')]:
        name='short'+suffix
        execute(cxx+[name+'.cpp','-o',name])
        execute(['./'+name],name+'.log',src)
        log=Path(name+'.log').read_text()
        print(log.strip())
        if suffix=='4':
            results=[r for r in log.splitlines() if 'survives=' in r]
            assert len(results)==27 and all(r.endswith('survives=0') for r in results)
            assert [r.split()[0] for r in results if ' nine=0 ' not in r]==['134','148']
    for name in ('prep.log', 'short5.log', 'short4.log'):
        if name == 'short4.log':
            def mathlog(path):
                return [[x for x in line.split() if not x.startswith(('tests=','pairs=','nodes='))] for line in path.read_text().splitlines()]
            assert mathlog(Path(name)) == mathlog(here/'expected'/name)
        else:
            assert Path(name).read_bytes()==(here/'expected'/name).read_bytes()
    execute(py+[str(here/'quartets'/'verify.py'),'18.magma'])
    if '--full' not in sys.argv:return
    execute(py+['crosscheck.py','18.magma'],'alt.txt')
    execute(cxx+['-DUNCOLORED','short4.cpp','-o','alt4'])
    execute(['./alt4'],'alt4.log','alt.txt')
    def compare(f):
        return [[t for t in r.split() if not t.startswith(('nodes=','tests=','pairs='))] for r in Path(f).read_text().splitlines()]
    assert compare('alt4.log')==compare('short4.log')
    print('All 27 cases agree with direct quartet generation and uncolored outer search.',flush=True)
    os.chdir('audit')
    execute(py+['rebase18.py'])
    for exe in ('rebase18','clique18'):
        execute(cxx+[exe+'.cpp','-o',exe])
    execute(['./rebase18'])
    if sys.byteorder!='little': raise RuntimeError('The alternate clique audit requires little endian.')
    execute(py+['clique18.py'],'audit.bin')
    execute(['./clique18'],'clique18.log','audit.bin')
    assert Path('clique18.log').read_bytes()==(here/'expected/clique18.log').read_bytes()
    print('Alternative clique totals:\n'+Path('clique18.log').read_text().strip(),flush=True)
    execute(py+['eight18.py'])
if __name__=='__main__':
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'): raise RuntimeError('Enable all assertions')
    cat=Path(sys.argv[1]).resolve()
    original=Path.cwd()
    with TemporaryDirectory() as work:
        d=Path(work)
        for p in here.iterdir():
            if p.suffix in ('.cpp','.py','.txt'):shutil.copy(p,d/p.name)
        for name in ('audit',):shutil.copytree(here/name,d/name)
        shutil.copy(cat,d/'18.magma')
        os.chdir(d)
        try: verify()
        finally:os.chdir(original)
    print('All requested checks passed.')
