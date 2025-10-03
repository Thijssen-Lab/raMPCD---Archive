#ifndef LOGLEVEL_H
#define LOGLEVEL_H

///
/// @brief Incremental debug levels
///
/// Incremental debug levels for logging purposes. Each level also implies all lower levels.
///
enum class LogLevel {
    All = -1, ///< Base level, not intended for use by users. Show log irrespective of the user's log level.
    Critical = 0, ///< Critical messages that indicate a serious error ONLY
    Info = 1, ///< Informational messages that highlight the progress of the application at a coarse-grained level.
    Debug = 2 ///< Debug messages that are intended for developers to diagnose issues in the code.
};

inline LogLevel LogLevelFromString(const std::string& str) {
    if (str == "All") {
        return LogLevel::All;
    } else if (str == "Critical") {
        return LogLevel::Critical;
    } else if (str == "Info") {
        return LogLevel::Info;
    } else if (str == "Debug") {
        return LogLevel::Debug;
    } else {
        throw std::invalid_argument("Invalid log level string: " + str);
    }
}

#endif //LOGLEVEL_H
