# Optional orchestration test: requires g++, Python 3 and Bash. Uses a GetPot/libMesh shim, not real MPI.
from pathlib import Path
import tempfile, shutil, subprocess, os, re, sys
from mock_ph_pbs import run_chain
project=Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory() as temp:
    t=Path(temp); (t/'bin').mkdir(); (t/'examples').symlink_to(project/'examples',target_is_directory=True)
    shutil.copy(project/'src/include/Time_PH_common.h',t)
    (t/'carl_headers.h').write_text(r'''#include <iostream>
#include <string>
#include <fstream>
#include <sstream>
#include <map>
#include <vector>
#include <algorithm>
#include <cstdlib>
#define homemade_assert_msg(test,msg) do {if(!(test)){std::cerr<<msg<<std::endl; std::exit(1);}}while(0)
namespace libMesh { struct Comm{int size(){return 1;}}; struct LibMeshInit{LibMeshInit(int,char**){} Comm comm(){return Comm();}}; struct PerfLog{PerfLog(const char*){}}; }
class GetPot {
 std::map<std::string,std::string> values; std::string current;
 public:
 GetPot(){} GetPot(int argc,char** argv){for(int i=1;i+1<argc;i+=2)values[argv[i]]=argv[i+1];}
 bool search(int,const char* a,const char* b=nullptr){for(auto k:{a,b}) if(k&&values.count(k)){current=values[k];return true;}return false;}
 std::string next(const std::string& def){return current.empty()?def:current;}
 void parse_input_file(std::string path,const char*,const char*,const char*){std::ifstream f(path);std::string line,k,v;while(std::getline(f,line)){std::istringstream in(line);if(!(in>>k)||k[0]=='#')continue;std::getline(in,v);auto start=v.find_first_not_of(" \t");if(start==std::string::npos)continue;v=v.substr(start);if(v[0]=='\'')v=v.substr(1,v.find('\'',1)-1);else v=v.substr(0,v.find_first_of(" \t\r"));values[k]=v;}}
};
''')
    exe=t/'bin/CArl_Time_PH_setup'
    subprocess.run(['g++','-std=c++11','-Wall','-Wextra','-I',str(t),str(project/'src/execs/CArl_Time_PH/CArl_Time_PH_setup.cpp'),'-o',str(exe)],check=True)
    ph=project/'examples/coupled_traction_dyn_test/Time_PH_solver/Barre_traction'; cwd=t/'bin'
    for case,macro,m,n in [('smoke','A',5,2),('m1','A',1,400),('m5','A',5,80),('m5_Bmacro','B',5,80)]:
        inp=(ph/f'LOCAL_setup_Time_PH_{case}.txt').read_text(); root=t/case
        inp=re.sub(r'^RunFolder .+$',f'RunFolder {root}',inp,flags=re.M); f=t/(case+'.txt');f.write_text(inp)
        x=subprocess.run([str(exe),'-i',str(f)],cwd=cwd,text=True,capture_output=True); assert x.returncode==0,x.stderr
        for domain in ['A','B']:
            data=dict(l.split(maxsplit=1) for l in (root/f'domain_{domain}.txt').read_text().splitlines()); assert data['TimeRole']==('MACRO' if domain==macro else 'MICRO');assert int(data['Substeps'])==(1 if domain==macro else m);assert data['SystemType']==('Macro' if domain=='A' else 'Micro');assert Path(data['TimeDiscretization']).exists(); assert str(root) in data['OutputBaseMatrix']
        for script in ('prepare.sh','run.sh'): subprocess.run(['bash','-n',str(root/script)],check=True)
        progress=dict(l.split(maxsplit=1) for l in (root/'Time_PH_progress.dat').read_text().splitlines())
        assert progress['Status']=='WAITING' and progress['MacroStep']=='0' and progress['MacroSteps']==str(n)
        meta=(root/'Time_PH_grids.dat').read_text();assert f'Macro {macro}\n' in meta and f'Subcycling {m}\n' in meta
        print(case, 'OK: roles, spatial types, grids, substeps, generated Bash')
    inp=(ph/'LOCAL_setup_Time_PH_smoke.txt').read_text()
    for name,grid in [('duration','0 7.1771e-6 11'),('initial','1 7.1771e-6 10'),('ratio','0 2.3923666666666667e-5 3'),('fractional','0 7.1771e-6 10.5')]:
        g=t/(name+'.dat');g.write_text(grid+'\n'); root=t/name
        cfg=re.sub(r'^RunFolder .+$',f'RunFolder {root}',inp,flags=re.M);cfg=re.sub(r'^TimeDiscretizationB .+$',f'TimeDiscretizationB {g}',cfg,flags=re.M);f=t/(name+'.txt');f.write_text(cfg)
        x=subprocess.run([str(exe),'-i',str(f)],cwd=cwd,text=True,capture_output=True);assert x.returncode!=0 and not root.exists(),(name,x.stdout,x.stderr); print(name,'OK: rejected before creating run folder')
    # Check the actual setup script in PBS mode and the generated prep ordering with stand-ins.
    inp=(ph/'PBS_setup_Time_PH_m5.txt').read_text();root=t/'pbs';inp=re.sub(r'^RunFolder .+$',f'RunFolder {root}',inp,flags=re.M);f=t/'pbs.txt';f.write_text(inp)
    subprocess.run([str(exe),'-i',str(f)],cwd=cwd,check=True,capture_output=True)
    subprocess.run(['bash','-n',str(root/'run.pbs')],check=True)
    for name in ['CArl_build_intersections','CArl_assemble_coupling','libmesh_init_dyn_lin_homogeneous__min_x_clamped','libmesh_init_dyn_lin_homogeneous__max_x_traction']:
        p=cwd/name;p.write_text('#!/bin/bash\nprintf "%s %s\\n" "$0" "$*" >> "'+str(t/'calls')+'"\n');p.chmod(0o755)
    p=cwd/'mpirun';p.write_text('#!/bin/bash\nshift 2\nexec "$@"\n');p.chmod(0o755)
    env=dict(os.environ,PATH=str(cwd)+':'+os.environ['PATH']);subprocess.run(['bash',str(root/'prepare.sh')],cwd=cwd,env=env,check=True,capture_output=True)
    calls=(t/'calls').read_text().splitlines();assert len(calls)==4 and 'domain_A.txt' in calls[2] and 'domain_B.txt' in calls[3] and (root/'prepared.ok').exists();print('PBS generated script and preparation: OK (fake MPI and assembly executables)')
    p=cwd/'libmesh_init_dyn_lin_homogeneous__min_x_clamped';p.write_text('#!/bin/bash\nexit 7\n');p.chmod(0o755)
    root=t/'smoke';x=subprocess.run(['bash',str(root/'prepare.sh')],cwd=cwd,env=env,capture_output=True);assert x.returncode!=0 and not (root/'prepared.ok').exists();print('Assembly failure: OK, no prepared.ok')
    # New free-bar configuration and optional exact box path (generation only).
    free=ph.parent/'Barre_libre'
    for case in ['smoke','smoke_box']:
        root=t/('free_'+case); inp=(free/f'LOCAL_setup_Time_PH_{case}.txt').read_text()
        f=t/('free_'+case+'.txt'); f.write_text(re.sub(r'^RunFolder .+$',f'RunFolder {root}',inp,flags=re.M))
        subprocess.run([str(exe),'-i',str(f)],cwd=cwd,check=True,capture_output=True)
        for script in ['prepare.sh','run.sh']: subprocess.run(['bash','-n',str(root/script)],check=True)
        assert 'BoundaryType TRACTION_Z0' in (root/'domain_A.txt').read_text()
        assert 'BoundaryType NONE' in (root/'domain_B.txt').read_text()
        assert (root/'assemble_coupling_box.txt').exists()==(case=='smoke_box')
        print('free '+case+' generation: OK')
    root=t/'external_guard'; inp=(free/'LOCAL_setup_Time_PH_smoke_box.txt').read_text()
    inp=re.sub(r'^RunFolder .+$',f'RunFolder {root}',inp,flags=re.M)
    f=t/'external_guard.txt';f.write_text(inp+f'\nExternalSolverB /bin/true\nSEMCaseB {t}\nExternalSolverBValidated NO\n')
    x=subprocess.run([str(exe),'-i',str(f)],cwd=cwd,capture_output=True,text=True)
    assert x.returncode!=0 and not root.exists() and 'not validated' in x.stderr
    print('external solver validation guard: OK')
    if '--setup-only' in sys.argv: sys.exit(0)
    # Run the full generated driver against deterministic stand-ins. Check both
    # the zero-residual branch and the normal multi-iteration branch, as well as
    # failure before publication. Stand-ins do not perform numerical solves.
    mock = cwd/'mock_stage.py'
    mock.write_text(r'''#!/usr/bin/env python3
import os, sys, pathlib
name=pathlib.Path(sys.argv[0]).name
args=sys.argv[1:]
if name.startswith('libmesh_init_dyn_') or name.startswith('libmesh_assemble_rhs_dyn__') or name=='libmesh_update_init_cond' or name.startswith('CArl_FETI_'):
    assert args.pop(0)=='--time-ph', (name,args)
p=pathlib.Path(args[args.index('-i')+1]); cfg=dict(x.split(maxsplit=1) for x in p.read_text().splitlines())
mode=''; j=0
if name=='libmesh_solve_linear_system':
    assert set(cfg)=={'SysMatrix','SysRHSVector','OutputBase','SysEps','SysIterDiv'}, cfg
    assert args==['-i',str(p),'-sysksp_type','cg','-syspc_type','jacobi','-sysksp_norm_type','unpreconditioned','-sysksp_atol','1e-50','-sysksp_initial_guess_nonzero','false'],args
    folder=p.parent; root=folder.parent.parent; dom=p.stem[-1]; step=int(folder.name.split('_')[-1]); mode,j=(folder/f'context_{dom}').read_text().split(); j=int(j)
    assert cfg['SysMatrix']==str(root/f'system_matrices/traction_model_{dom}_sys_mat.petscmat')
    assert cfg['SysRHSVector']==str(folder/f'local_{dom}_rhs.petscvec')
    assert cfg['OutputBase']==str(folder/f'local_{dom}')
    assert pathlib.Path(cfg['SysRHSVector']).is_file()
    assert not pathlib.Path(cfg['OutputBase']+'_sys_sol_vec.petscvec').exists(), 'stale solve output'
else:
    root=pathlib.Path(cfg['RunFolder']); step=int(args[args.index('--step')+1]) if '--step' in args else 0
    folder=root/'scratch'/f'step_{step}'; dom=cfg.get('Domain','I'); mode=args[args.index('--mode')+1] if '--mode' in args else ''
    j=int(args[args.index('--substep')+1]) if '--substep' in args else 0
    if dom in ('A','B') and ('assemble_rhs_dyn__' in name or name=='libmesh_update_init_cond'):
        assert args==['-i',str(p)],args
        state=dict(line.split(maxsplit=1) for line in (root/f'Time_PH_state_{dom}.dat').read_text().splitlines())
        step=int(state['MacroStep']); mode=state['Phase']; j=int(state['Substep']); folder=root/'scratch'/f'step_{step}'
# Inspect live snapshots from inside each stand-in, before returning.
def snapshot(p): return dict(line.split(maxsplit=1) for line in p.read_text().splitlines())
if step:
    progress=snapshot(root/'Time_PH_progress.dat')
    assert progress['MacroStep']==str(step) and progress['Status']=='RUNNING' and progress['AcceptedMacroSteps']==str(step-1),progress
    if dom in ('A','B'):
        local=snapshot(root/f'Time_PH_state_{dom}.dat')
        assert local['MacroStep']==str(step) and local['Phase']==mode and progress['Phase']==mode, (local,progress)
        assert local['Status']=='RUNNING' and local['Substep']==str(j) and local['CompletedSubsteps']==str(max(0,j-1)),local
        assert local['LocalTimeStep']==str((step-1)*int(local['Substeps'])+j if j else 0),local
        op='ASSEMBLE_RHS' if 'assemble_rhs_dyn__' in name else ('SOLVE_LINEAR_SYSTEM' if name=='libmesh_solve_linear_system' else ('RECONSTRUCT' if mode=='RECONSTRUCT' else 'UPDATE_NEWMARK'))
        assert local['Operation']==op,local
        count=folder/'mock_iterations'
        expected=(int(count.read_text())+1 if count.exists() else 1) if mode=='LINKED' else 0
        assert local['FETIIteration']==progress['FETIIteration']==str(expected),(local,progress)
    elif name=='CArl_FETI_iterate':
        count=folder/'mock_iterations'; expected=int(count.read_text())+1 if count.exists() else 1
        assert progress['Phase']=='FETI_ITERATE' and progress['FETIIteration']==str(expected) and progress['CompletedFETIIterations']==str(expected-1),progress
        for d in 'AB':
            local=snapshot(root/f'Time_PH_state_{d}.dat')
            assert local['Status']=='COMPLETED' and local['CompletedSubsteps']==local['Substeps'] and local['FETIIteration']==str(expected),local
with open(root/'mock_calls.log','a') as log: log.write(f'{step} {name} {dom} {mode or "-"} {j}\n')
def vector(path):
    path=pathlib.Path(path);path.write_text('mock vector\n');pathlib.Path(str(path)+'.info').write_text('mock info\n')
def state(base):
    for field in ('disp','vel','acc'):vector(str(base)+'_'+field+'.petscvec')
def status(s): (folder/'PH_interface_status.dat').write_text(s+'\n')
def trajectory(): return folder/f'{ {"FREE":"free","LINKED":"linked_work","CORRECT":"linked_final"}[mode]}_{dom}_'
if 'libmesh_init_dyn_' in name:
    state(cfg['OutputBaseInitCond'])
elif 'assemble_rhs_dyn__' in name:
    n=int(cfg['Substeps']); assert 1<=j<=n
    if j>1: assert pathlib.Path(str(trajectory())+str(j-1)+'_vel.petscvec').is_file()
    elif mode=='FREE' and step>1: assert (root/'scratch'/f'step_{step-1}'/f'accepted_{dom}_vel.petscvec').exists()
    if mode!='FREE': assert (folder/f'ext_solver_{dom}_rhs.petscvec').exists()
    if mode=='FREE' and step>1 and cfg['TimeRole']=='MICRO': assert (root/'scratch'/f'step_{step-1}'/f'ext_solver_{dom}_rhs.petscvec').exists()
    (folder/f'context_{dom}').write_text(f'{mode} {j}')
    vector(folder/f'local_{dom}_rhs.petscvec')
elif name=='CArl_FETI_setup_init':
    vector(folder/'FETI_iter__phi__current.petscvec')
elif name=='libmesh_solve_linear_system':
    if os.environ.get('MOCK_FAIL_LINEAR')=='1' and step==2 and dom=='B' and mode=='LINKED' and j==2:sys.exit(8)
    vector(cfg['OutputBase']+'_sys_sol_vec.petscvec')
elif name=='CArl_FETI_setup_finish':
    for d in 'AB':assert (folder/f'ext_solver_u0_{d}_sys_sol_vec.petscvec').exists()
    (folder/'FETI_convergence.dat').write_text('0 1\n')
    if step==1: status('CONVERGED')
    else:
        for d in 'AB':vector(folder/f'ext_solver_{d}_rhs.petscvec')
        status('ITERATING')
elif name=='CArl_FETI_iterate':
    for d in 'AB':assert (folder/f'ext_solver_{d}_sys_sol_vec.petscvec').exists()
    countfile=folder/'mock_iterations'; count=int(countfile.read_text())+1 if countfile.exists() else 1;countfile.write_text(str(count))
    status('CONVERGED' if count==2 else 'ITERATING')
elif name=='CArl_FETI_solution':
    assert (folder/'PH_interface_status.dat').read_text().strip()=='CONVERGED'
    for d in 'AB':vector(folder/f'ext_solver_{d}_rhs.petscvec')
elif name=='libmesh_update_init_cond':
    n=int(cfg['Substeps'])
    if mode=='RECONSTRUCT':
        for j in range(1,n+1):
            for base in ('free','linked_final'):assert (folder/f'{base}_{dom}_{j}_vel.petscvec').exists()
            vector(folder/f'result_coupled_solution_{dom}_{(step-1)*n+j}.petscvec')
        state(folder/f'accepted_{dom}')
    else:
        assert (folder/f'context_{dom}').read_text()==f'{mode} {j}'
        assert (folder/f'local_{dom}_sys_sol_vec.petscvec').is_file()
        state(str(trajectory())+str(j))
        if j==n:vector(folder/(f'ext_solver_u0_{dom}_sys_sol_vec.petscvec' if mode=='FREE' else f'ext_solver_{dom}_sys_sol_vec.petscvec'))
elif name=='CArl_Time_PH_iterate_finish':
    for d in 'AB':assert (folder/f'accepted_{d}_vel.petscvec').exists()
    if os.environ.get('MOCK_FAIL_VERIFY')=='1' and step==2:sys.exit(9)
    (folder/'PH_velocity_jump.dat').write_text('0 0 0 0 1e-12\n')
else: raise AssertionError(name)
''')
    mock.chmod(0o755)
    names=['libmesh_init_dyn_lin_homogeneous__min_x_clamped','libmesh_init_dyn_lin_homogeneous__max_x_traction',
           'libmesh_assemble_rhs_dyn__min_x_clamped','libmesh_assemble_rhs_dyn__max_x_dirichlet','libmesh_solve_linear_system',
           'libmesh_update_init_cond','CArl_FETI_setup_init','CArl_FETI_setup_finish','CArl_FETI_iterate','CArl_FETI_solution','CArl_Time_PH_iterate_finish']
    for name in names:
        dst=cwd/name
        if dst.exists():dst.unlink()
        dst.symlink_to(mock)
    for command in ('qsub','qdel'):
        dest=cwd/command; dest.symlink_to(project/'tests/mock_ph_pbs.py')
    for case,macro,m,fail,scheduler,parallel in [('m1_driver','A',1,False,'LOCAL','YES'),('m5_driver','A',5,False,'LOCAL','NO'),('Bmacro_driver','B',5,False,'PBS','YES'),('pbs_m1','A',1,False,'PBS','YES'),('pbs_m5','A',5,False,'PBS','YES'),('pbs_serial','A',5,False,'PBS','NO'),('pbs_failed_linear','A',5,True,'PBS','YES'),('pbs_failed_verify','A',5,True,'PBS','YES'),('pbs_failed_submit','A',5,True,'PBS','YES'),('failed_verify','A',5,True,'LOCAL','YES'),('failed_linear','A',5,True,'LOCAL','YES')]:
        if os.environ.get('PH_TEST_CASE') and case!=os.environ['PH_TEST_CASE']: continue
        root=t/case; cfg=(ph/'LOCAL_setup_Time_PH_smoke.txt').read_text()
        cfg=re.sub(r'^RunFolder .+$',f'RunFolder {root}',cfg,flags=re.M)
        cfg=re.sub(r'^ParallelDomains .+$',f'ParallelDomains {parallel}',cfg,flags=re.M)
        if scheduler=='PBS':
            cfg=cfg.replace('ClusterSchedulerType LOCAL','ClusterSchedulerType PBS')+'\nScriptFile '+str(ph/'common_script_time_ph.pbs')+'\n'
        for d in 'AB':
            n=2 if d==macro else 2*m;grid=t/f'{case}_{d}.dat';grid.write_text(f'0 {1e-3/n:.17g} {n}\n')
            cfg=re.sub(r'^TimeDiscretization'+d+r' .+$',f'TimeDiscretization{d} {grid}',cfg,flags=re.M)
        conf=t/(case+'.txt');conf.write_text(cfg)
        subprocess.run([str(exe),'-i',str(conf)],cwd=cwd,check=True,capture_output=True)
        fail_kind=case[4:] if case.startswith('pbs_') else case
        runenv=dict(env,MOCK_FAIL_VERIFY='1' if fail_kind=='failed_verify' else '0',MOCK_FAIL_LINEAR='1' if fail_kind=='failed_linear' else '0',MOCK_FAIL_SUBMIT='1' if fail_kind=='failed_submit' else '0')
        if scheduler=='PBS':
            subprocess.run(['bash','-n',str(root/'run.pbs')],check=True)
            x=run_chain(root,cwd,runenv)
        else:
            x=subprocess.run(['bash',str(root/'run.sh')],cwd=cwd,env=runenv,text=True,capture_output=True)
        assert (x.returncode!=0)==fail,(case,x.stdout,x.stderr,[(a.name,a.read_text()) for a in (root/'scratch').glob('step_*/*.log')])
        if fail_kind=='failed_submit':
            assert (root/'Time_PH_state.dat').read_text().strip()=='0'
            assert 'Status FAILED' in (root/'Time_PH_progress.dat').read_text()
            assert list((root/'mock_pbs').glob('*.cancel')), 'already submitted sibling not cancelled'
            assert not any('FREE' in line for line in (root/'mock_calls.log').read_text().splitlines()), 'unexpected successor execution'
            print(case,'OK: partial qsub failure cancels already submitted successor and prevents publication')
            continue
        accepted=1 if fail else 2
        assert int((root/'Time_PH_state.dat').read_text())==accepted
        progress=dict(l.split(maxsplit=1) for l in (root/'Time_PH_progress.dat').read_text().splitlines())
        assert progress['MacroStep']=='2' and progress['AcceptedMacroSteps']==str(accepted)
        assert progress['Status']==('FAILED' if fail else 'COMPLETED'),progress
        assert progress['Phase']==({'failed_linear':'LINKED','failed_verify':'VERIFY'}.get(fail_kind,'FINISHED')),progress
        assert progress['CompletedFETIIterations']==('0' if fail_kind=='failed_linear' else '2'),progress
        log=(root/'Time_PH_progress.log').read_text()
        assert 'Macro 1/2 accepted=1 FETI=0 completed=0 MACRO_STEP COMPLETED' in log
        if fail_kind!='failed_linear':
            for it in (1,2): assert f'Macro 2/2 accepted=1 FETI={it} completed={it} FETI_ITERATE COMPLETED' in log
        for d in 'AB':
            local=dict(l.split(maxsplit=1) for l in (root/f'Time_PH_state_{d}.dat').read_text().splitlines())
            n=1 if d==macro else m
            assert local['TimeRole']==('MACRO' if d==macro else 'MICRO') and local['Substeps']==str(n),local
            if not fail: assert local['Status']=='COMPLETED' and local['Phase']=='ACCEPTED' and local['CompletedSubsteps']==str(n) and local['LocalTimeStep']==str(2*n),local
            if fail_kind=='failed_linear' and d=='B': assert local['Status']=='FAILED' and local['Phase']=='LINKED' and local['Operation']=='SOLVE_LINEAR_SYSTEM' and local['Substep']=='2' and local['CompletedSubsteps']=='1' and local['FETIIteration']=='1',local
            linked=(root/'scratch/step_2'/f'{d}_LINKED.log').read_text()
            for it in range(1,2 if fail_kind=='failed_linear' else 3):
                for j in range(1,2 if fail_kind=='failed_linear' and d=='B' else n+1):
                    assert f'FETI={it} Domain={d} {local["TimeRole"]} LINKED Substep {j}/{n} completed={j} SUBSTEP COMPLETED' in linked,linked
        for d in 'AB':
            n=1 if d==macro else m
            assert len(list((root/'Results').glob(f'coupled_solution_{d}_*.petscvec')))==1+accepted*n
        assert len(list((root/'Results').glob('lambda_*.petscvec')))==accepted
        assert len((root/'Results'/'PH_velocity_jump.dat').read_text().splitlines())==accepted
        calls=[line.split() for line in (root/'mock_calls.log').read_text().splitlines()]
        for k in (1,2):
            stage=[c for c in calls if c[0]==str(k)]
            interfaces=[c[1] for c in stage if c[2]=='I']
            expected=['CArl_FETI_setup_init','CArl_FETI_setup_finish']+(['CArl_FETI_iterate']*2 if k==2 else [])+['CArl_FETI_solution','CArl_Time_PH_iterate_finish']
            if fail_kind=='failed_linear' and k==2:
                assert interfaces==['CArl_FETI_setup_init','CArl_FETI_setup_finish'],interfaces
                assert any(c[1]=='libmesh_solve_linear_system' and c[2:] == ['B','LINKED','2'] for c in stage)
                assert not any(c[1]=='libmesh_update_init_cond' and c[2:] == ['B','LINKED','2'] for c in stage)
                continue
            assert interfaces==expected,(case,k,interfaces)
            for d in 'AB':
                dc=[(c[1],c[3],int(c[4])) for c in stage if c[2]==d]
                rhs='libmesh_assemble_rhs_dyn__'+('min_x_clamped' if d=='A' else 'max_x_dirichlet')
                n=1 if d==macro else m
                phases=['FREE']+(['LINKED']*2 if k==2 else [])+['CORRECT']
                expected_calls=[(exe,phase,j) for phase in phases for j in range(1,n+1) for exe in (rhs,'libmesh_solve_linear_system','libmesh_update_init_cond')]+[('libmesh_update_init_cond','RECONSTRUCT',0)]
                assert dc==expected_calls,(case,k,d,dc)
        for k in range(1,accepted+1):
            f=root/'scratch'/f'step_{k}'
            assert not list(f.glob('local_*.petscvec*')) and not list(f.glob('linked_work_*.petscvec*')) and not list(f.glob('linked_final_*.petscvec*')) and not list(f.glob('free_*.petscvec*'))
        print(case,'OK: RHS/linear/Newmark for each local substep, zero/iterative CG branches, result counts, live progress snapshots and cleanup' + ('; failure stops publication' if fail else ''))
print('Scope: C++ setup compiled with GetPot/libMesh shim; real PETSc/libMesh/MPI assembly and solves not exercised.')
