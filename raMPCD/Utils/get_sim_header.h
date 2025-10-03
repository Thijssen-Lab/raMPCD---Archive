#ifndef GET_SIM_HEADER_H
#define GET_SIM_HEADER_H

#include <string>
#include <sstream>

#include "Utils/defines.h"
#include "Utils/GitStatus.h"

inline std::string get_sim_header(const bool includeGitStatus = false) {
    std::stringstream ss;
    ss << "raMPCD" << " - " << "reactive active Multi-Particle Collision Dynamics" << std::endl
       << std::endl
       << "FLOCK - Thijssen Lab @ Niels Bohr Institute, Copenhagen University" << std::endl
       << "Started 2025." << std::endl
       << std::endl;

    if (includeGitStatus) {
        ss << GitStatus::GetStatus() << std::endl
           << std::endl;
    }

    return ss.str();
}

#endif //GET_SIM_HEADER_H
