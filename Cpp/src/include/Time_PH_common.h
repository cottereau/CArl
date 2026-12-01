#ifndef TIME_PH_COMMON_H_
#define TIME_PH_COMMON_H_

#include "carl_headers.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sys/stat.h>

namespace carl {
namespace time_ph {

struct TimeGrid { double t0, dt; unsigned int n; };

inline bool nearly_equal(double a, double b) {
    return std::isfinite(a) && std::isfinite(b) &&
        std::abs(a-b) <= 1.e-10 * std::max(std::abs(a), std::abs(b));
}
inline TimeGrid read_grid(const std::string& path) {
    TimeGrid g; long long n;
    std::string extra;
    std::ifstream in(path.c_str());
    homemade_assert_msg((in >> g.t0 >> g.dt >> n) && std::isfinite(g.t0) &&
        std::isfinite(g.dt) && g.dt > 0. && n > 0 &&
        n <= std::numeric_limits<int>::max(), "Invalid time grid: " + path);
    homemade_assert_msg(!(in >> extra) || extra[0]=='#', "Unexpected data in time grid: " + path);
    g.n = static_cast<unsigned int>(n);
    homemade_assert_msg(std::isfinite(g.dt*g.n) && std::isfinite(g.t0+g.dt*g.n) &&
        std::isfinite(4./(g.dt*g.dt)) && std::isfinite(2./g.dt), "Invalid time range or Newmark coefficients: " + path);
    return g;
}
inline void check_newmark(const std::string& path) {
    double beta, gamma;
    std::ifstream in(path.c_str());
    homemade_assert_msg((in >> beta >> gamma) && nearly_equal(beta, .25) &&
        nearly_equal(gamma, .5), "PH CG currently requires beta=0.25, gamma=0.5: " + path);
}
inline std::string required(GetPot& parser, const std::string& key) {
    std::string val;
    homemade_assert_msg(parser.search(1,key.c_str()), "Missing " + key);
    val = parser.next(val);
    homemade_assert_msg(!val.empty(), "Empty " + key);
    return val;
}
inline std::string optional(GetPot& parser, const std::string& key, const std::string& def) {
    if(parser.search(1,key.c_str())) return parser.next(def);
    return def;
}
inline void input_file(GetPot& cmd, GetPot& parser) {
    std::string path;
    homemade_assert_msg(cmd.search(2,"--inputfile","-i"), "Usage: -i input_file");
    path = cmd.next(path);
    std::ifstream check(path.c_str());
    homemade_assert_msg(check.good(), "Cannot open " + path);
    parser.parse_input_file(path,"#","\n"," \t\n");
}
inline std::string step_folder(const std::string& root, unsigned int step) {
    return root + "/scratch/step_" + std::to_string(step);
}
inline void make_new_directory(const std::string& path) {
    homemade_assert_msg(::mkdir(path.c_str(),0755) == 0,
        "Cannot create (or already exists): " + path + ". Choose a fresh RunFolder.");
}
inline std::string shell_quote(const std::string& s) {
    std::string out="'";
    for(char c:s) out += (c=='\'' ? "'\\''" : std::string(1,c));
    return out+"'";
}
inline void check_stream(const std::ofstream& f, const std::string& name) {
    homemade_assert_msg(f.good(), "Cannot write " + name);
}
} // namespace time_ph
} // namespace carl
#endif
