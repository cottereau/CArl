#!/usr/bin/env python3
"""Finite audit of the affine box coupling kernel, not a SEM3D or libMesh run.
Requires Python 3, NumPy, g++; optional independent polynomial integration below.
"""
import pathlib, subprocess, tempfile, sys, hashlib, json, math
import numpy as np
from numpy.polynomial import Polynomial, Legendre
from numpy.polynomial.legendre import leggauss
ROOT=pathlib.Path(__file__).resolve().parents[1]
SOURCE=ROOT/'src/execs/sem_coupling/CArl_assemble_coupling_box_exact.cpp'

def mesh(path, zs, p, shift=0):
    # Deliberately permute global numbering to test the explicit map, not any SEM native numbering.
    g=np.r_[-1., Legendre.basis(p).deriv().roots(),1.]
    xyz=[]; ids={}; es=[]
    for lo,hi in zip(zs[:-1],zs[1:]):
        box=np.array([[0.,.1],[0.,.1],[lo,hi]])
        loc=[]
        for z in g:
            for y in g:
                for x in g:
                    pt=box[:,0]+(np.array([x,y,z])+1)/2*(box[:,1]-box[:,0])
                    key=tuple(np.round(pt,12))
                    if key not in ids:
                        ids[key]=len(xyz);xyz.append(pt)
                    loc.append(ids[key])
        es.append((box,np.array(loc)))
    nd=3*len(xyz); perm=np.roll(np.arange(nd)[::-1],shift)
    xyz=np.array(xyz); idx=perm.reshape(-1,3)
    with path.open('w') as f:
        f.write('CARL_BOX_MAP_V1 %d %d\n'%(nd,len(es)))
        for box,loc in es:
            f.write(str(p)+' '+' '.join('%.17g'%x for x in box.flat)+'\n')
            for row in idx[loc]:f.write(' '.join(map(str,row))+'\n')
    return dict(p=p,g=g,xyz=xyz,idx=idx,es=es,nd=nd)

def read(path):
    data=path.read_bytes(); magic,n,m,nnz=np.frombuffer(data,dtype='>i4',count=4)
    assert magic==1211216 and len(data)==16+4*(n+nnz)+8*nnz
    counts=np.frombuffer(data,dtype='>i4',count=n,offset=16)
    cols=np.frombuffer(data,dtype='>i4',count=nnz,offset=16+4*n)
    vals=np.frombuffer(data,dtype='>f8',count=nnz,offset=16+4*(n+nnz))
    assert counts.sum()==nnz and np.all(cols>=0) and np.all(cols<m) and np.all(np.isfinite(vals))
    result=np.zeros((n,m));result[np.repeat(np.arange(n),counts),cols]=vals
    assert pathlib.Path(str(path)+'.info').read_text()=='-matload_block_size 1\n'
    return result

def field(m,fn):
    out=np.zeros(m['nd']);out[m['idx'].ravel()]=np.asarray([fn(x) for x in m['xyz']]).ravel();return out

def polynomial_basis(g,lo,hi,L,H):
    # Independent representation on [0,1] of the *intersection*; integrate coefficients analytically.
    t=Polynomial([2*(L-lo)/(hi-lo)-1,2*(H-L)/(hi-lo)])
    out=[]
    for i,x in enumerate(g):
        poly=Polynomial([1.])
        for j,y in enumerate(g):
            if i!=j:poly*= (t-y)/(x-y)
        out.append((poly,poly.deriv()/(H-L)))
    return out

def exact_reference(M,S,width,rigidity,lo,hi):
    # Independent analytic tensor products on the overlap; only selected one-element case.
    a,ai=M['es'][0]; b,bi=S['es'][0]
    arr=[]
    for d in range(3):
        x=polynomial_basis(M['g'],*a[d],lo[d],hi[d]);y=polynomial_basis(S['g'],*b[d],lo[d],hi[d]);
        ar=np.zeros((2,2,len(x),len(y)))
        for r in range(2):
            for s in range(2):
                for i in range(len(x)):
                    for j in range(len(y)):
                        ip=(x[i][r]*y[j][s]).integ();ar[r,s,i,j]=(ip(1)-ip(0))*(hi[d]-lo[d])
        arr.append(ar)
    out=np.zeros((M['nd'],S['nd'])); nm=M['p']+1;ns=S['p']+1
    def prod(i,j,r=-1,s=-1):
        I=[i%nm,(i//nm)%nm,i//(nm*nm)];J=[j%ns,(j//ns)%ns,j//(ns*ns)]
        return math.prod(arr[d][int(d==r),int(d==s),I[d],J[d]] for d in range(3))
    for i,ni in enumerate(ai):
        for j,nj in enumerate(bi):
            mass=rigidity/width**2*prod(i,j);grad=rigidity*sum(prod(i,j,d,d) for d in range(3))
            for c in range(3):
                for d in range(3):
                    out[M['idx'][ni,c],S['idx'][nj,d]]=rigidity*prod(i,j,d,c)+(mass+grad if c==d else 0.)
    return out

def relative(a,b):return np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300)

def main():
    print('source_sha256',hashlib.sha256(SOURCE.read_bytes()).hexdigest())
    print(subprocess.check_output(['g++','--version'],text=True).splitlines()[0],sys.version.split()[0],np.__version__)
    with tempfile.TemporaryDirectory() as tmp:
        d=pathlib.Path(tmp);exe=d/'assemble';out=d/'output';out.mkdir()
        subprocess.run(['g++','-std=c++11','-O2','-Wall','-Wextra','-Werror','-pedantic',str(SOURCE),'-o',str(exe)],check=True)
        def run(A,B,M):
            a=mesh(d/'A.map',*A);b=mesh(d/'B.map',*B);m=mesh(d/'M.map',*M)
            cfg=d/'input.txt';cfg.write_text('MapA %s\nMapB %s\nMediatorMap %s\nCouplingWidth 0.2\nCouplingRigidity 3.0\nOutputFolder %s\n'%(d/'A.map',d/'B.map',d/'M.map',out))
            subprocess.run([str(exe),'-i',str(cfg)],check=True)
            ca,cb,cm=[read(out/('coupling_matrix_'+n+'.petscmat')) for n in ('macro','micro','mediator')]
            assert ca.shape==(m['nd'],a['nd']) and cb.shape==(m['nd'],b['nd']) and cm.shape==(m['nd'],m['nd'])
            sym=relative(cm,cm.T);mineig=np.linalg.eigvalsh(cm)[0];assert sym<2e-14 and mineig>0
            worst=0.
            for fn in [lambda x: [1,0,0],lambda x:[0,1,0],lambda x:[0,0,1],lambda x:[x[0],2*x[1],3*x[2]],lambda x:[x[2],-x[0],x[1]],lambda x:[x[1],-x[0],0]]:
                ref=cm@field(m,fn)
                worst=max(worst,relative(ca@field(a,fn),ref),relative(cb@field(b,fn),ref))
            assert worst<2e-12,worst
            print('symmetry',sym,'min eigenvalue',mineig,'max constant/affine transfer relative error',worst)
            return a,b,m,ca,cb,cm,cfg
        # Non-coincident partial boxes and different polynomial degrees, with explicit numbering permutations.
        a,b,m,ca,cb,cm,cfg=run(([0.,.6],1,3),([.2,1.],4,7),([.25,.55],1,9))
        lo=np.array([0.,0.,.25]);hi=np.array([.1,.1,.55])
        for S,C in [(a,ca),(b,cb),(m,cm)]:
            err=relative(C,exact_reference(m,S,.2,3.,lo,hi));print('independent polynomial integral relative error',err);assert err<1e-10
        # Actual bar geometry: 26 FEM cells / 13 SEM cells, p=4, 2 Q1 mediator cells.
        a,b,m,ca,cb,cm,cfg=run((np.linspace(0,2.6,27),1,5),(np.linspace(2.4,5,14),4,19),([2.4,2.5,2.6],1,0))
        # Misaligned B break inside overlap and both high-order bases.
        run(([0,.43,.9],2,1),([.2,.36,.7],3,2),([.25,.55],2,3))
        # Deliberate incomplete coverage; fail before writing matrix files.
        mesh(d/'B.map',[.4,.7],2,0)
        result=subprocess.run([str(exe),'-i',str(cfg)],capture_output=True,text=True);assert result.returncode!=0 and 'not fully covered' in result.stderr,result.stderr
        print('Incomplete mediator coverage correctly rejected.')
    print('PASS: tested finite cases only; no SEM3D/native libMesh solve or general HEX geometry claim.')
if __name__=='__main__':main()
