#ifndef EPHOTO_FVCB_FALLBACK_H
#define EPHOTO_FVCB_FALLBACK_H
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

inline bool ephoto_fvcb_fallback_enabled()
{
    const char* value=std::getenv("EPHOTO_FVCB_FALLBACK");
    return value && std::string(value)=="1";
}

// Restrict fallback to known numerical failures. In particular, do not hide
// invalid inputs, unknown exceptions, or an invalid Ci search interval.
inline bool ephoto_fvcb_recoverable(const std::string& reason)
{
    if(reason.find("ePhotosynthesis Ci solver failed:")!=std::string::npos) {
        if(reason.find("invalid Ci search interval")!=std::string::npos) return false;
        for(const char* marker:{"ode_status=retries_exhausted","ode_status=timeout",
            "no valid sign-changing Ci bracket found","final Ci evaluation failed",
            "final local Ci residual exceeds tolerance","Reached the maximum number of iterations.",
            "Bracket stopped shrinking.","Division by zero occurred.",
            "Function returned a nonfinite value:"})
            if(reason.find(marker)!=std::string::npos) return true;
        return false;
    }
    for(const char* marker:{"strict final conductance residual exceeds tolerance",
        ": conductance solve failed:",": could not bracket conductance",
        ": nonfinite conductance residual",": conductance refinement exhausted its iteration limit"})
        if(reason.find(marker)!=std::string::npos) return true;
    return false;
}

// Primary contains the entire existing recovery chain. FvCB is called only
// after that chain throws; never use this around individual residual trials.
template<class Primary,class Fallback>
auto ephoto_with_fvcb_last_resort(Primary&& primary,Fallback&& fallback,
    bool use_ephoto,bool& used,const std::string& context) -> decltype(primary())
{
    used=false;
    try {return primary();}
    catch(const std::runtime_error& original) {
        if(!use_ephoto || !ephoto_fvcb_fallback_enabled() || !ephoto_fvcb_recoverable(original.what())) throw;
        try {
            auto result=fallback();
            used=true;
            std::cerr<<"ePhoto FvCB last-resort fallback accepted: "<<context
                <<" reason="<<original.what()<<'\n'<<std::flush;
            return result;
        } catch(const std::exception& failed) {
            throw std::runtime_error(std::string(original.what())+"; last-resort FvCB also failed: "+failed.what());
        }
    }
}
#endif
