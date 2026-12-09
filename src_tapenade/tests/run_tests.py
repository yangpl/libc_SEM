#!/usr/bin/env python3
"""Whole-misfit AD: sanitizers, finite differences, generated full-tape reference,
Tapenade schedule instrumentation, forward parity and L-BFGS-B FWI.
"""
import concurrent.futures
import argparse
from fixtures import write_case
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tempfile
import numpy as np

HERE=Path(__file__).resolve().parents[1]
ROOT=HERE.parent
CORE='cstd lbfgsb acq_init_close sim_init_close mesh_init_proj langrange_gll mass_matrix_init setup_rho_cij examine_dt_dx computing_box timestepping apply_abc extract_wavefield read_write_data setup_data_weight log_exp_scaling'.split()
LOCAL='do_fwi do_modeling fg_fwi engine sem_objective'.split()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference',type=Path,
                        help='Optional prebuilt elastic executable for cross-implementation comparisons')
    reference=parser.parse_args().reference
    if reference is not None:
        reference=reference.resolve(strict=True)
    tap_home=os.environ.get('TAPENADE_HOME')
    if not tap_home: tap_home=str(Path(shutil.which('tapenade')).resolve().parents[1])
    adkit=Path(tap_home)/'ADFirstAidKit'
    tap=os.environ.get('TAPENADE',str(Path(tap_home)/'bin/tapenade'))
    subprocess.run(['make','-C',str(HERE),'-j4'],check=True,stdout=subprocess.DEVNULL)
    flags=shlex.split(os.environ.get('TEST_CFLAGS','-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-pie -no-pie'))
    with tempfile.TemporaryDirectory(prefix='sem_full_ad_') as temp:
        tmp=Path(temp); build=tmp/'build'; build.mkdir()
        full=tmp/'full'; full.mkdir()
        subprocess.run(['sh','generate_ad.sh',tap,str(full)],cwd=HERE,check=True)
        # No binomial directive in the independently generated full-tape oracle.
        assert 'adBinomial_init' not in (full/'sem_objective_b.c').read_text()
        assert 'adBinomial_init' in (HERE/'generated/sem_objective_b.c').read_text()
        cpp=['-I'+str(ROOT/'include'),'-I'+str(HERE),'-I'+str(adkit)]
        runtime=build/'adStack.c'
        subprocess.run(['python3',str(HERE/'prepare_runtime.py'),str(adkit/'adStack.c'),str(runtime)],check=True)
        sources=[*[HERE/f'{name}.c' for name in CORE],
                 *[HERE/f'{name}.c' for name in LOCAL],
                 HERE/'generated/sem_step.c',HERE/'generated/sem_material.c',
                 runtime,adkit/'adBinomial.c', HERE/'main.c',HERE/'tests/test_gradient.c',HERE/'tests/test_optimizer.c',
                 *[HERE/'generated'/f'{name}_b.c' for name in ('sem_objective','sem_step','sem_material')],
                 *[full/f'{name}_b.c' for name in ('sem_objective','sem_step','sem_material')]]
        objects={src:build/f'{i}_{src.stem}.o' for i,src in enumerate(sources)}
        def compile_one(src):
            proc=subprocess.run(['mpicc',*flags,*cpp,'-c',str(src),'-o',str(objects[src])],text=True,capture_output=True)
            if proc.returncode: raise RuntimeError(proc.stdout+proc.stderr)
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(compile_one,sources))
        tests=[HERE/'main.c',HERE/'tests/test_gradient.c',HERE/'tests/test_optimizer.c']
        common=[str(objects[p]) for p in sources if p not in tests and not p.name.endswith('_b.c')]
        sem=tmp/'sem2d'; full_sem=tmp/'sem2d_full'; gradient=tmp/'test_gradient'; optimizer=tmp/'test_optimizer'
        for exe,entry,ad_dir,extra in ((sem,HERE/'main.c',HERE/'generated',[]),
                (full_sem,HERE/'main.c',full,[]),
                (gradient,HERE/'tests/test_gradient.c',HERE/'generated',['-Wl,--wrap=adBinomial_next'])):
            adj=[str(objects[ad_dir/f'{name}_b.c']) for name in ('sem_objective','sem_step','sem_material')]
            subprocess.run(['mpicc',*flags,str(objects[entry]),*common,*adj,*extra,'-lfftw3','-lm','-lpthread','-o',str(exe)],check=True)
        subprocess.run(['mpicc',*flags,str(objects[HERE/'tests/test_optimizer.c']),
                        objects[HERE/'cstd.c'],objects[HERE/'lbfgsb.c'],'-lm','-o',str(optimizer)],check=True)
        env=dict(os.environ,ASAN_OPTIONS='detect_leaks=0')
        def run(exe,extra,ranks=1,ok=True):
            cmd=[str(exe),*args,*extra]
            if ranks>1: cmd=['mpirun','--oversubscribe','-np',str(ranks),*cmd]
            result=subprocess.run(cmd,cwd=tmp,env=env,text=True,capture_output=True,timeout=240)
            if ok and (result.returncode or re.search('runtime error:|AddressSanitizer:',result.stderr)):
                raise RuntimeError(result.stdout[-10000:]+result.stderr)
            if not ok:
                assert result.returncode!=0
                return result
            for line in result.stdout.splitlines():
                if line.startswith('PASS'): print(line,flush=True)
            return result
        def cost(text):
            return float(next(line.split('=')[1] for line in text.splitlines() if line.startswith('obj =')))
        def read_grad(): return np.fromfile(tmp/'gradient_final',np.float32).copy()
        fwi=['idxpar=1,2','dxwdat=100','xwdat=0.5,1','nc=3']
        def compare(flags,ranks=1):
            if reference is not None:
                ref=run(reference,['mode=4',*fwi,*flags],ranks); gref=read_grad()
            out=run(sem,['mode=4',*fwi,*flags],ranks); gad=read_grad()
            tape=run(full_sem,['mode=4',*fwi,*flags],ranks); gtape=read_grad()
            fullerror=np.linalg.norm(gad.astype(float)-gtape)/np.linalg.norm(gtape)
            assert np.array_equal(gad,gtape),fullerror
            if reference is not None:
                error=np.linalg.norm(gad.astype(float)-gref)/np.linalg.norm(gref)
                assert error<3e-5,error
                assert abs(cost(out.stdout)/cost(ref.stdout)-1)<3e-6
                print(f'PASS external reference gradient L2={error:.6g}',flush=True)
            assert cost(out.stdout)==cost(tape.stdout)
            print('PASS generated full-tape objective/gradient bitwise equal',flush=True)
        args=write_case(tmp)
        run(optimizer,[])
        for free,box in ((0,0),(1,0),(1,1)):
            args=write_case(tmp)
            flags_case=[f'freesurf={free}',f'computing_box={box}']
            run(reference if reference is not None else full_sem,['mode=0',*flags_case])
            traces=[(tmp/f'dat_v{c}0000').read_bytes() for c in ('z','x')]
            run(sem,['mode=0',*flags_case])
            assert traces==[(tmp/f'dat_v{c}0000').read_bytes() for c in ('z','x')]
            np.full(525,1700,np.float32).tofile(tmp/'vp.bin')
            np.full(525,850,np.float32).tofile(tmp/'vs.bin')
            print(f'PASS forward bitwise parity freesurf={free} computing_box={box}',flush=True)
            compare(flags_case)
            run(gradient,[*fwi,*flags_case])
        # Last-sample inclusion and the nt=1/nsnap=0 boundary of the runtime.
        args=write_case(tmp)
        args=[a if not a.startswith('nt=') else 'nt=1' for a in args]
        run(sem,['mode=0'])
        np.full(525,1700,np.float32).tofile(tmp/'vp.bin')
        single=[a for a in fwi if not a.startswith('nc=')]+['mode=4','nsnap=0']
        c=run(sem,single); g=read_grad()
        f=run(full_sem,single); assert np.array_equal(g,read_grad()) and cost(c.stdout)==cost(f.stdout)
        print('PASS nt=1, nsnap=0 matches generated full-tape reference',flush=True)
        for component in ('vx','vz'):
            args=write_case(tmp)
            flags_case=['isrc_vx=1','isrc_vz=1','mxx=.3','mzz=.2','mzx=.1',
                        'idat_vx='+str(int(component=='vx')),'idat_vz='+str(int(component=='vz'))]
            run(sem,['mode=0',*flags_case])
            np.full(525,1700,np.float32).tofile(tmp/'vp.bin')
            compare([*flags_case,'muteopt=1','ntaper=0','xmute1=100,200','tmute1=0,0'])
            print(f'PASS mixed source and single {component} component',flush=True)
        args=write_case(tmp)
        (tmp/'topo.txt').write_text('8 0\n15 60\n5 120\n12 180\n6 240\n')
        topo=(tmp/'topo.txt').read_bytes()
        acquisition=tmp/'acqui.txt'
        acquisition.write_text(acquisition.read_text()+'90 145 0 0 0 0\n35 40 0 0 0 1\n35 170 0 0 0 1\n')
        flags_case=['topography=1','freesurf=1','computing_box=0']
        run(sem,['mode=0',*flags_case],2)
        np.full(525,1700,np.float32).tofile(tmp/'vp.bin')
        np.full(525,850,np.float32).tofile(tmp/'vs.bin')
        compare(flags_case,2)
        run(gradient,[*fwi,*flags_case],2)
        assert topo==(tmp/'topo.txt').read_bytes()
        for bounds in (0,1):
            out=run(sem,['mode=1',*flags_case,'idxpar=1,2','nc=3','niter=3','nls=20','preco=1',
                        'dxwdat=100','xwdat=1',f'bound={bounds}','minpar=1400,600','maxpar=2100,1200'],2)
            values=[float(line.split('=')[1]) for line in out.stdout.splitlines() if line.startswith('obj =')]
            history=(tmp/'iterate.txt').read_text()
            rows=[line for line in history.splitlines() if line.split() and line.split()[0].isdigit()]
            assert len(rows)==4 and values[-1]<values[0]
            assert 'Line search failed' not in history and 'Maximum iteration number reached' in history
            print(f'PASS L-BFGS-B optimizer, two-shot joint FWI bound={bounds}: objective ratio={values[-1]/values[0]:.7g}',flush=True)
        # Reject unsupported inversion controls and runtime budgets explicitly.
        for invalid in (['idxpar=0'],['nc=0'],['nc=99'],['dr=2'],['nsnap=2']):
            keys={p.split('=')[0] for p in invalid}
            good=[p for p in fwi if p.split('=')[0] not in keys]
            run(sem,['mode=4',*flags_case,*good,*invalid],ok=False)
        print('PASS invalid controls/checkpoint budgets rejected',flush=True)
        print('All full-misfit Tapenade tests passed.',flush=True)

if __name__=='__main__': main()
