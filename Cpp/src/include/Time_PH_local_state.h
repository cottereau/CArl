#ifndef TIME_PH_LOCAL_STATE_H_
#define TIME_PH_LOCAL_STATE_H_

#include "Time_PH_common.h"
#include <map>
#include <sstream>

namespace carl { namespace time_ph {

struct LocalTimeState {
    std::string mode;
    unsigned int step, substep;
};

// Each domain owns its state file; the driver writes it before every
// operation and advances CompletedSubsteps only after a successful update.
// No solver reads the other domain's state or modifies this file.
inline LocalTimeState read_local_time_state(const std::string& root,
        const std::string& domain, const std::string& role,
        unsigned int substeps, unsigned int total_steps, bool updating) {
    const std::string path=root+"/Time_PH_state_"+domain+".dat";
    std::ifstream in(path.c_str());
    homemade_assert_msg(in.good(), "Cannot open "+path);
    std::map<std::string,std::string> fields;
    std::string line,key,value,extra;
    while(std::getline(in,line)) {
        std::istringstream row(line);
        homemade_assert_msg((row>>key>>value) && !(row>>extra) && fields.count(key)==0,
            "Invalid local state line: "+path);
        fields[key]=value;
    }
    homemade_assert_msg(in.eof() && !in.bad(), "Cannot read "+path);
    const auto get=[&](const std::string& name)->std::string {
        const auto it=fields.find(name);
        homemade_assert_msg(it!=fields.end(), "Missing "+name+" in "+path);
        return it->second;
    };
    const auto counter=[&](const std::string& name)->unsigned int {
        const std::string text=get(name);
        homemade_assert_msg(!text.empty() && text.find_first_not_of("0123456789")==std::string::npos,
            "Invalid counter "+name+" in "+path);
        const unsigned long long n=std::stoull(text);
        homemade_assert_msg(n<=std::numeric_limits<int>::max(), "Counter too large: "+name);
        return static_cast<unsigned int>(n);
    };
    homemade_assert_msg(substeps>0 && total_steps%substeps==0, "Invalid local grid");
    LocalTimeState s;
    s.mode=get("Phase"); s.step=counter("MacroStep"); s.substep=counter("Substep");
    const unsigned int done=counter("CompletedSubsteps"), iteration=counter("FETIIteration");
    homemade_assert_msg(get("Domain")==domain && get("TimeRole")==role &&
        counter("Substeps")==substeps && counter("MacroSteps")==total_steps/substeps &&
        s.step>0 && s.step<=total_steps/substeps && get("Status")=="RUNNING",
        "Inconsistent local PH state: "+path);
    homemade_assert_msg((s.mode=="LINKED" && iteration>0) || (s.mode!="LINKED" && iteration==0),
        "Inconsistent FETI iteration in "+path);
    if(s.mode=="RECONSTRUCT") {
        homemade_assert_msg(updating && get("Operation")=="RECONSTRUCT" &&
            s.substep==0 && done==0 && counter("LocalTimeStep")==0,
            "Invalid reconstruction state: "+path);
    } else {
        homemade_assert_msg((s.mode=="FREE" || s.mode=="LINKED" || s.mode=="CORRECT") &&
            get("Operation")== (updating?"UPDATE_NEWMARK":"ASSEMBLE_RHS") &&
            s.substep>0 && s.substep<=substeps && done==s.substep-1 &&
            counter("LocalTimeStep")== (s.step-1)*substeps+s.substep,
            "Invalid substep state: "+path);
    }
    return s;
}
} } // namespace carl::time_ph
#endif
