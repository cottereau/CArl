#ifndef CARL_TIME_PH_LOAD_H
#define CARL_TIME_PH_LOAD_H
#include <cmath>
#include <string>
namespace carl { namespace time_ph {
// Amplitude is a total force [N] for TRACTION_Z0, displacement [m] for the legacy case.
inline double load_amplitude(const std::string& boundary,double t,double amplitude,double omega,double cycles) {
    const double pi=std::acos(-1.);
    if(boundary=="TRACTION_Z0") {
        if(omega<=0. || cycles<=0. || t<0.) return 0.;
        const double T=cycles*2.*pi/omega;
        if(t>=T) return 0.;
        const double w=std::sin(pi*t/T);
        return amplitude*std::sin(omega*t)*w*w;
    }
    // Preserve the original PH loading law for existing examples.
    return (omega>0. && t<cycles*2.*pi/omega) ? amplitude*std::sin(omega*t) : 0.;
}
} }
#endif
