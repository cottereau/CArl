#include "Time_PH_entrypoints.h"
// Independent terminal velocity check before accepting/publishing the macro step.
int main(int argc,char** argv) { return carl::time_ph::iterate_finish(argc,argv); }
