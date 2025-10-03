#ifndef GITSTATUSHANDLER_H
#define GITSTATUSHANDLER_H

#include <string>

#include "git_info.h"

///
/// @brief Static class to handle Git status information for the simulation.
///
/// Works by parsing the 'git_info.h' file, generated during the build process when make is run.
///
class GitStatus {
public:
    static const std::string& CommitHash() {
#ifdef GIT_INFO_UNAVAILABLE
        static const std::string hash = "";
#else
        static const std::string hash = GIT_COMMIT_HASH;
#endif
        return hash;
    }

    static const std::string& BranchName() {
#ifdef GIT_INFO_UNAVAILABLE
        static const std::string branch = "";
#else
        static const std::string branch = GIT_BRANCH_NAME;
#endif
        return branch;
    }

    static bool IsAvailable() {
#ifndef GIT_INFO_UNAVAILABLE
        return true;
#else
        return false;
#endif
    }

    static bool IsDirty() {
#ifdef GIT_INFO_UNAVAILABLE
        return false;
#else
        return GIT_IS_DIRTY == 1;
#endif
    }

    static std::string GetStatus() {
#ifdef GIT_INFO_UNAVAILABLE
        return "Git information is not available.";
#else
        return "Git branch: " + BranchName() + "\n" +
               "Commit hash: " + CommitHash() + "\n" +
               (IsDirty() ? "The repository is dirty (uncommitted changes)!" : "");
#endif
    }

    static std::string GetVersion() {
#ifdef GIT_INFO_UNAVAILABLE
        return "Version unknown - No git information";
#else
        return "Branch " + BranchName() + ", commit " + CommitHash() +
               (IsDirty() ? " (dirty)" : "");
#endif
    }
};

#endif //GITSTATUSHANDLER_H
