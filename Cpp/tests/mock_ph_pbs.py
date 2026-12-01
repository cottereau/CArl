#!/usr/bin/env python3
"""Tiny dependency scheduler for tests only. It does not emulate PBS/MPI."""
import json, os, pathlib, subprocess, sys, fcntl

def command():
    store=pathlib.Path(os.environ['MOCK_PBS_STORE'])
    with (store/'lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if pathlib.Path(sys.argv[0]).name=='qdel':
            for ident in sys.argv[1:]: (store/(ident+'.cancel')).touch()
            return
        args=sys.argv[1:]; opts={}
        while len(args)>1:
            key,val,*args=args; opts[key]=val
        assert len(args)==1, args
        n=len(list(store.glob('*.json')))+1; ident=f'{n}.mock'
        # A simulated submission rejection, after the first sibling was queued.
        if os.environ.get('MOCK_FAIL_SUBMIT')=='1' and opts.get('-v','').startswith('PH_STAGE=FREE_B,'):
            print('mock qsub rejection',file=sys.stderr);sys.exit(11)
        deps=opts.get('-W','depend=afterok:').split(':')[1:]
        deps=[d for d in deps if d]
        assert all((store/(d+'.json')).exists() for d in deps), deps
        env=dict(x.split('=',1) for x in opts.get('-v','').split(',') if x)
        assert len(opts.get('-N','PH_prepare'))<=15, opts
        (store/(ident+'.json')).write_text(json.dumps(dict(script=args[0],env=env,deps=deps,opts=opts)))
        print(ident)

def run_chain(root,cwd,env):
    store=root/'mock_pbs';store.mkdir();env=dict(env,MOCK_PBS_STORE=str(store))
    initial=subprocess.run(['qsub','-N','PH_prepare',str(root/'run.pbs')],cwd=cwd,env=env,text=True,capture_output=True,check=True).stdout.strip()
    finished={}; jobs={}; executions=[]
    while True:
        for p in store.glob('*.json'):
            jobs[p.stem]=json.loads(p.read_text())
        ready=[(i,j) for i,j in jobs.items() if i not in finished and not (store/(i+'.cancel')).exists() and all(finished.get(d)==0 for d in j['deps'])]
        if not ready: break
        # In normal cases run all simultaneously ready jobs in separate processes.
        # In failure cases use deterministic A-first order to avoid a race in
        # mock assertions on the global diagnostic status after sibling failure.
        ready.sort(key=lambda x:int(x[0].split('.')[0]))
        if env.get('MOCK_FAIL_LINEAR')=='1': ready=ready[:1]
        processes=[]
        for ident,j in ready:
            e=dict(env,**j['env'],PBS_JOBID=ident)
            out=(store/(ident+'.out')).open('w');err=(store/(ident+'.err')).open('w')
            proc=subprocess.Popen(['bash',j['script']],cwd=cwd,env=e,stdout=out,stderr=err)
            processes.append((ident,proc,out,err)); executions.append(ident)
        for ident,proc,out,err in processes:
            finished[ident]=proc.wait(timeout=120);out.close();err.close()
    assert initial in finished
    # Verify dependencies precisely, including sibling join and every next stage.
    for ident,j in jobs.items():
        st=j['env'].get('PH_STAGE','PREPARE')
        if st in ('SETUP_FINISH','ITERATE','RECONSTRUCT_START','VERIFY'):
            assert len(j['deps'])==2,(ident,j)
            depst={jobs[d]['env']['PH_STAGE'] for d in j['deps']}
            prefix={'SETUP_FINISH':'FREE','ITERATE':'LINKED','RECONSTRUCT_START':'CORRECT','VERIFY':'RECONSTRUCT'}[st]
            assert depst=={prefix+'_A',prefix+'_B'},(ident,j,depst)
        if st.endswith('_A'):
            bs=[(b,k) for b,k in jobs.items() if k['env'].get('PH_STAGE')==st[:-1]+'B' and k['env']['PH_STEP']==j['env']['PH_STEP'] and k['env']['PH_ITER']==j['env']['PH_ITER']]
            if bs:
                b,k=bs[0]
                assert set(k['deps']) in (set(j['deps']),set(j['deps'])|{ident})
    failure=any(v!=0 for v in finished.values())
    if not failure: assert set(jobs)==set(finished), (jobs,finished)
    else:
        # All failed-job dependents must remain unexecuted.
        for ident,j in jobs.items():
            if any(d in finished and finished[d]!=0 for d in j['deps']): assert ident not in finished
    return subprocess.CompletedProcess([],int(failure), '\n'.join((store/(i+'.out')).read_text() for i in executions), '\n'.join((store/(i+'.err')).read_text() for i in executions))

if __name__=='__main__': command()
