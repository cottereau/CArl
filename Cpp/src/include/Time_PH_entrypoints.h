#ifndef CARL_TIME_PH_ENTRYPOINTS_H
#define CARL_TIME_PH_ENTRYPOINTS_H
#include <cstring>
namespace carl { namespace time_ph {
inline bool take_flag(int& argc, char** argv) {
    for(int i=1;i<argc;++i) {
        if(std::strcmp(argv[i],"--time-ph")==0) {
            for(int j=i;j<argc;++j) argv[j]=argv[j+1];
            --argc;
            return true;
        }
    }
    return false;
}
int assemble(int argc,char** argv);
int assemble_rhs(int argc,char** argv);
int update_init_cond(int argc,char** argv);
int feti_setup_init(int argc,char** argv);
int feti_setup_finish(int argc,char** argv);
int feti_iterate(int argc,char** argv);
int feti_solution(int argc,char** argv);
int iterate_finish(int argc,char** argv);
} }
#endif
