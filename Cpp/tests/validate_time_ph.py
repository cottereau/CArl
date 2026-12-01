#!/usr/bin/env python3
"""Independent dense algebra checks, NOT a run of the C++ MPI executables.
Run: OPENBLAS_NUM_THREADS=1 python3 tests/validate_time_ph.py
Requires numpy/scipy (test only); reads the archived example matrices.
"""
from pathlib import Path
import hashlib
import json
import platform
import numpy as np
import scipy
from scipy.linalg import cho_factor, cho_solve

BASE = Path(__file__).resolve().parents[1] / 'tests/fixtures/Barre_traction'
DT = 7.1771e-6
INPUT_HASHES = {}

def read_mat(path):
    raw = path.read_bytes()
    INPUT_HASHES[str(path.relative_to(BASE))] = hashlib.sha256(raw).hexdigest()
    magic, n, m, nnz = np.frombuffer(raw, dtype='>i4', count=4)
    assert magic == 1211216 and len(raw) == 16+4*(n+nnz)+8*nnz
    counts = np.frombuffer(raw, dtype='>i4', count=n, offset=16)
    cols = np.frombuffer(raw, dtype='>i4', count=nnz, offset=16+4*n)
    vals = np.frombuffer(raw, dtype='>f8', count=nnz, offset=16+4*(n+nnz))
    out = np.zeros((n, m)); out[np.repeat(np.arange(n), counts), cols] = vals
    return out

def read_domain(id):
    prefix = BASE/'system_matrices'/('traction_model_'+id)
    M,D,K,E = (read_mat(Path(str(prefix)+suffix)) for suffix in ['_M_sys_mat.petscmat','_C_sys_mat.petscmat','_K_sys_mat.petscmat','_sys_mat.petscmat'])
    diff = E-K-4/DT**2*M-2/DT*D
    diag = np.diag(diff)
    tol = max(1e-12*np.linalg.norm(E),1e-8*1e10)
    assert np.linalg.norm(diff-np.diag(diag)) <= tol
    assert np.all(np.minimum(abs(diag),abs(diag-1e10)) <= tol)
    p = np.where(diag>5e9,1e10,0.)
    assert np.count_nonzero(p) == (12 if id=='A' else 4)
    Kp=K+np.diag(p)
    assert np.linalg.norm(E-(Kp+4/DT**2*M+2/DT*D))/np.linalg.norm(E)<1e-12
    # Historical archived benchmark only; production PH now assembles directly.
    print(f'Domain {id}: {np.count_nonzero(p)} penalty DOFs, min eig(M)={np.linalg.eigvalsh(M)[0]:.6g}, min eig(K+P)={np.linalg.eigvalsh(Kp)[0]:.6g}')
    return M,D,Kp, p if id=='B' else np.zeros_like(p)

class Domain:
    def __init__(self,M,D,K,h):
        self.M,self.D,self.K,self.h=M,D,K,h
        self.factor=cho_factor(K+4/h**2*M+2/h*D)
    def advance(self,state,force):
        u,v,a=state; h=self.h
        uhat=u+h*v+h*h/4*a
        vhat=v+h/2*a
        rhs=force+4/h**2*(self.M@uhat)+2/h*(self.D@uhat)-self.D@vhat
        un=cho_solve(self.factor,rhs)
        an=4/h**2*(un-uhat)
        vn=2/h*(un-u)-v # implementation uses displacement_to_velocity
        return np.array([un,vn,an])
    def trajectory(self,state,forces):
        out=[]
        for f in forces:
            state=self.advance(state,f);out.append(state)
        return np.array(out)
    def zero(self,cols=None):
        return np.zeros((3,self.M.shape[0]) if cols is None else (3,self.M.shape[0],cols))
    def terminal_response(self,C,s):
        return self.trajectory(self.zero(C.shape[0]),[(j/s)*C.T for j in range(1,s+1)])[-1,1]

# Second, independent formulation: solve the simultaneous system for ALL u,v,a,
# with physical equilibrium and the two Newmark kinematic identities per step.
# Used for small random systems to check the split algorithm without using its recurrence.
def independent_global(Ms,Ds,Ks,Cs,hs,substeps,old,loads,lam0):
    sizes=[len(M) for M in Ms]; L=len(lam0)
    starts=[0,3*sizes[0]*substeps[0]]
    n=starts[1]+3*sizes[1]*substeps[1]
    A=np.zeros((n+L,n+L)); b=np.zeros(n+L)
    def block(i,j,f):
        d=sizes[i]; start=starts[i]+3*d*j+f*d; return slice(start,start+d)
    for i,(M,D,K,C,h,s) in enumerate(zip(Ms,Ds,Ks,Cs,hs,substeps)):
        d=sizes[i]; eye=np.eye(d); sign=-1 if i==0 else 1
        for j in range(s):
            u,v,a=[block(i,j,f) for f in range(3)]; alpha=(j+1)/s
            A[u,u]=K; A[u,v]=D; A[u,a]=M; A[u,n:]=-sign*alpha*C.T
            b[u]=loads[i][j]+sign*(1-alpha)*C.T@lam0
            A[v,u]=eye; A[v,v]=-h/2*eye
            A[a,v]=eye; A[a,a]=-h/2*eye
            if j==0:
                b[v]=old[i][0]+h/2*old[i][1]; b[a]=old[i][1]+h/2*old[i][2]
            else:
                pu,pv,pa=[block(i,j-1,f) for f in range(3)]
                A[v,pu]=-eye; A[v,pv]=-h/2*eye
                A[a,pv]=-eye; A[a,pa]=-h/2*eye
        A[n:,block(i,s-1,1)]=-sign*C
    x=np.linalg.solve(A,b)
    return [np.array([[x[block(i,j,f)] for f in range(3)] for j in range(substeps[i])]) for i in range(2)],x[n:]

def split(domains,Cs,substeps,old,loads,lam0,H=None):
    free=[]
    for i,(dom,C,s) in enumerate(zip(domains,Cs,substeps)):
        sign=-1 if i==0 else 1
        free.append(dom.trajectory(old[i],[f+sign*(1-(j+1)/s)*(C.T@lam0) for j,f in enumerate(loads[i])]))
    r=Cs[0]@free[0][-1,1]-Cs[1]@free[1][-1,1]
    if H is None: H=sum(C@dom.terminal_response(C,s) for C,dom,s in zip(Cs,domains,substeps))
    lam=np.linalg.solve(H,r)
    total=[]
    for i,(dom,C,s) in enumerate(zip(domains,Cs,substeps)):
        sign=-1 if i==0 else 1
        resp=dom.trajectory(dom.zero(),[(j+1)/s*(C.T@lam) for j in range(s)])
        total.append(free[i]+sign*resp)
    return total,lam,H,r

def relative(x,y):
    return np.linalg.norm(x-y)/max(1e-30,np.linalg.norm(y))

rng=np.random.default_rng(60211); errors=[]; sym=[]; min_eig=[]
for case in range(30):
    Ms=[];Ds=[];Ks=[];Cs=[];old=[];loads=[]
    m=[1,2,3,5,10][case%5]; ss=[1,m] if case%2==0 else [m,1]
    hs=[.12/s for s in ss]; lam0=rng.normal(size=2)
    for s,n in zip(ss,[4,5]):
        def spd():
            q=rng.normal(size=(n,n)); return q.T@q+.2*np.eye(n)
        Ms.append(spd()); Ds.append(spd()*.3); Ks.append(spd()*3)
        Cs.append(rng.normal(size=(2,n))); old.append(rng.normal(size=(3,n)))
        loads.append(rng.normal(size=(s,n)))
    doms=[Domain(M,D,K,h) for M,D,K,h in zip(Ms,Ds,Ks,hs)]
    states,lam,H,r=split(doms,Cs,ss,old,loads,lam0)
    ref,reflam=independent_global(Ms,Ds,Ks,Cs,hs,ss,old,loads,lam0)
    errors.append(max(relative(states[0],ref[0]),relative(states[1],ref[1]),relative(lam,reflam)))
    sym.append(relative(H,H.T)); min_eig.append(np.linalg.eigvalsh((H+H.T)/2)[0])
assert max(errors)<1e-10 and max(sym)<1e-10 and min(min_eig)>0
print('30 random systems, m=1,2,3,5,10, both time roles: max relative independent-global discrepancy',max(errors),'max relative skew',max(sym),'min eigenvalue',min(min_eig))

# Archived real matrices: operator and several full steps, both time assignments.
data=[read_domain(id) for id in 'AB']
Cs=[read_mat(BASE/'coupling_matrices'/f'coupling_matrix_{id}.petscmat') for id in ('macro','micro')]
# Rescale BOTH couplings equally, only in this test, to avoid unit-conditioning artifacts.
scale=max(np.linalg.norm(C) for C in Cs); Cs=[C/scale for C in Cs]
actual=[]
for ss in ([1,1],[1,2],[1,5],[1,10],[5,1]):
    m=max(ss); hs=[DT*m/s for s in ss]; doms=[Domain(*d[:3],h) for d,h in zip(data,hs)]
    H=sum(C@dom.terminal_response(C,s) for C,dom,s in zip(Cs,doms,ss))
    skew=relative(H,H.T); ev=np.linalg.eigvalsh((H+H.T)/2)
    assert skew<1e-10 and ev[0]>0
    old=[d.zero() for d in doms]; lam0=np.zeros(Cs[0].shape[0]); jump=0.; replay_error=0.
    for step in range(3):
        loads=[]
        for d,s,h in zip(data,ss,hs):
            loads.append([d[3]*np.sin(17500*((step*s+j)*h)) for j in range(1,s+1)])
        total,lam,_,r=split(doms,Cs,ss,old,loads,lam0,H)
        traces=[C@x[-1,1] for C,x in zip(Cs,total)]
        jump=max(jump,np.linalg.norm(traces[0]-traces[1])/max(np.linalg.norm(r),*[np.linalg.norm(x) for x in traces],1e-30))
        for i,(d,C,s) in enumerate(zip(doms,Cs,ss)):
            sign=-1 if i==0 else 1
            replay=d.trajectory(old[i],[f+sign*C.T@((1-(j+1)/s)*lam0+(j+1)/s*lam) for j,f in enumerate(loads[i])])
            replay_error=max(replay_error,relative(total[i],replay))
        old=[x[-1] for x in total];lam0=lam
    assert jump<1e-9 and replay_error<1e-8
    row={'substeps':ss,'relative_skew':skew,'min_eig':float(ev[0]),'max_relative_jump':jump,'max_relative_replay_error':replay_error}
    actual.append(row); print('Archived matrix check:',row)
print('PASS (dense algebra only; no C++/MPI execution).')
print(json.dumps({'assertion_tested':'split Newmark vs simultaneous global solve on 30 seeded cases; real archived matrices penalty recovery, symmetry, positive eigenvalues and 3 macro-steps for 5 time-grid pairs', 'numpy':np.__version__,'scipy':scipy.__version__,'python':platform.python_version(),'seed':60211,'input_hashes':INPUT_HASHES,'random_max_error':max(errors),'random_max_skew':max(sym),'random_min_eigenvalue':min(min_eig),'archived':actual},indent=2))
