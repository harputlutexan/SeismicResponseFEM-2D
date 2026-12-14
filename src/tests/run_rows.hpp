// Stage 13: helpers shared by the run tests s_01, s_02, b_01, b_04.
// Source: docs/math/13_system_verification.md, Part A, A2 step 3 and A3; docs/plan/acceptance_criteria.md (S13 rules).
// Per row: one line "  obs <ID> <what> value <v> limit <op> <l>" (not counted by the gate) and then exactly one PASS or
// FAIL line from testfw.hpp. A missing file or a failed reference check is a FAIL that names the cause; tf::skip is
// never used. Only ratios and counts are printed: no record or site value reaches the log.
#pragma once

#include <cmath>
#include <cstdio>
#include <exception>
#include <functional>
#include <memory>
#include <string>

#include "testfw.hpp"

namespace rows {

// A computation done once; if it throws, every row that needs it fails with the same message.
template <class T>
class Once {
public:
    explicit Once(std::function<T()> f) : f_(std::move(f)) {}
    const T& get() {
        if (!done_) {
            done_ = true;
            try {
                value_ = std::make_unique<T>(f_());
            } catch (const std::exception& e) {
                error_ = e.what();
            }
        }
        if (!value_) throw tf::Failure("cannot be evaluated: " + error_);
        return *value_;
    }

private:
    std::function<T()> f_;
    bool done_ = false;
    std::unique_ptr<T> value_;
    std::string error_;
};

// value <= limit (a NaN or Inf is not met).
inline void le(const char* id, const char* what, double value, double limit) {
    std::printf("  obs %s %s value %.6e limit <= %.6e\n", id, what, value, limit);
    if (!(std::isfinite(value) && value <= limit)) {
        char buf[200];
        std::snprintf(buf, sizeof buf, ": value %.6e not finite or exceeds limit %.6e", value, limit);
        throw tf::Failure(std::string(what) + buf);
    }
}

// value >= limit (a NaN or Inf is not met).
inline void ge(const char* id, const char* what, double value, double limit) {
    std::printf("  obs %s %s value %.6e limit >= %.6e\n", id, what, value, limit);
    if (!(std::isfinite(value) && value >= limit)) {
        char buf[200];
        std::snprintf(buf, sizeof buf, ": value %.6e not finite or below limit %.6e", value, limit);
        throw tf::Failure(std::string(what) + buf);
    }
}

}  // namespace rows
