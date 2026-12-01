"""Compile the production local-state reader with a minimal CArl header shim.
No numerical libraries or MPI are exercised."""
from pathlib import Path
import subprocess, tempfile, shutil

include = Path(__file__).resolve().parents[1] / 'src/include'
with tempfile.TemporaryDirectory() as temp:
    t = Path(temp)
    for f in ('Time_PH_common.h', 'Time_PH_local_state.h'):
        shutil.copy(include/f, t)
    (t/'carl_headers.h').write_text('''#include <iostream>
#include <string>
#include <cstdlib>
#include <algorithm>
#define homemade_assert_msg(test,msg) do {if(!(test)){std::cerr<<msg<<std::endl;std::exit(1);}}while(0)
struct GetPot {bool search(int,const char*,const char* = nullptr){return false;} std::string next(const std::string& s){return s;} void parse_input_file(std::string,const char*,const char*,const char*){}};
''')
    (t/'reader.cpp').write_text('''#include "Time_PH_local_state.h"
int main(int argc,char** argv) {
    if(argc!=6) return 2;
    const auto s=carl::time_ph::read_local_time_state(argv[1],argv[2],argv[3],std::stoul(argv[4]),10,std::string(argv[5])=="UPDATE");
    std::cout<<s.mode<<" "<<s.step<<" "<<s.substep<<"\\n";
}
''')
    subprocess.run(['g++','-std=c++11','-Wall','-Wextra',str(t/'reader.cpp'),'-o',str(t/'reader')],check=True)
    base=dict(Domain='B',TimeRole='MICRO',MacroStep=2,MacroSteps=2,Phase='LINKED',FETIIteration=3,Substep=3,Substeps=5,CompletedSubsteps=2,LocalTimeStep=8,Operation='ASSEMBLE_RHS',Status='RUNNING',UpdatedUTC='-')
    def check(label, edits, valid, stage='RHS', domain='B', role='MICRO', n=5, remove=None, extra=''):
        data=dict(base,**edits)
        if remove: del data[remove]
        f=t/f'Time_PH_state_{domain}.dat'
        f.write_text(''.join(f'{k} {v}\n' for k,v in data.items())+extra)
        x=subprocess.run([str(t/'reader'),str(t),domain,role,str(n),stage],capture_output=True,text=True)
        assert (x.returncode==0)==valid,(label,x.stderr)
        if valid: assert x.stdout.strip()==f"{data['Phase']} {data['MacroStep']} {data['Substep']}",x.stdout
        print(label,'OK')
    check('linked micro j=3',{},True)
    check('new CG action starts at j=1',dict(Substep=1,CompletedSubsteps=0,LocalTimeStep=6,FETIIteration=4),True)
    check('last micro update',dict(Substep=5,CompletedSubsteps=4,LocalTimeStep=10,Operation='UPDATE_NEWMARK'),True,'UPDATE')
    check('macro single step',dict(Domain='A',TimeRole='MACRO',MacroSteps=10,Substeps=1,Substep=1,CompletedSubsteps=0,LocalTimeStep=2),True,domain='A',role='MACRO',n=1)
    check('reconstruct',dict(Phase='RECONSTRUCT',FETIIteration=0,Substep=0,CompletedSubsteps=0,LocalTimeStep=0,Operation='RECONSTRUCT'),True,'UPDATE')
    for label,edit in [('wrong domain',dict(Domain='A')),('wrong role',dict(TimeRole='MACRO')),('invalid substep',dict(Substep=6)),('inconsistent count',dict(CompletedSubsteps=3)),('wrong index',dict(LocalTimeStep=9)),('wrong total',dict(Substeps=1)),('failed state',dict(Status='FAILED')),('wrong operation',dict(Operation='UPDATE_NEWMARK')),('missing CG iteration',dict(FETIIteration=0)),('bad counter',dict(Substep='3a'))]:
        check(label,edit,False)
    check('missing field',{},False,remove='Phase')
    check('duplicate field',{},False,extra='Substep 3\n')
print('Production state reader tested with header shim, no PETSc/libMesh/MPI.')

# Exercise the actual Bash stopping criterion emitted by write_driver, without
# starting a numerical run. It is intentionally the same function as in run.sh.
source=(include.parent/'execs/CArl_Time_PH/CArl_Time_PH_setup.cpp').read_text()
start=source.index('read_local_completed() {')
end=source.index('# PH is orchestrated here.',start)
fn=source[start:end]
with tempfile.TemporaryDirectory() as temp:
    p=Path(temp)/'Time_PH_state_B.dat'
    base=dict(Domain='B',Phase='LINKED',MacroStep=2,FETIIteration=3,Substep=3,Substeps=5,CompletedSubsteps=3,Operation='SUBSTEP',Status='COMPLETED')
    for label,changes,expect in [('intermediate',{},'3'),('terminal',dict(Substep=5,CompletedSubsteps=5),'5'),('initial',dict(Substep=0,CompletedSubsteps=0,Operation='PREPARE_LINEAR_INPUT',Status='RUNNING'),'0'),('stale iteration',dict(FETIIteration=2),None),('overflow',dict(Substep=6,CompletedSubsteps=6),None),('inconsistent substep',dict(Substep=4),None),('invalid status',dict(Status='FAILED'),None),('bad counter',dict(CompletedSubsteps='03'),None)]:
        p.write_text(''.join(f'{k} {v}\n' for k,v in dict(base,**changes).items()))
        x=subprocess.run(['bash','-c',fn+'\nroot=$1; step=2; feti_iteration=3; read_local_completed B LINKED 5','bash',temp],capture_output=True,text=True)
        assert (x.returncode==0)==(expect is not None),(label,x.stderr)
        if expect is not None: assert x.stdout.strip()==expect
        print('Bash counter:',label,'OK')
