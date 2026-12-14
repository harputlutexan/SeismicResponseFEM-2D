// Copied unchanged from the 1D project (read-only source), 2026-12-05.
// Source: code/tests/testfw.hpp
// Source sha256: a8df9ca463ae145830b5d2b0889ba2681f4b04f5cf3c3645c5541037e5ce7e21
// Only this header comment was added; the content below is the original.
// Tiny test framework: tests are registered by their math-file ID, every test runs,
// each prints "<ID> PASS", "<ID> FAIL: <reason>" or "<ID> SKIPPED (<reason>)", and run_all()
// returns non-zero if any test failed (a skipped test is not a failure). A failed check throws,
// which ends only the current test. tf::skip() is used only where a math file allows it
// (10-g without the client record, 10 §5).
#pragma once

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

namespace tf {

struct Failure : std::runtime_error {
    using std::runtime_error::runtime_error;
};

// Thrown by skip(): the test is reported as SKIPPED and counted neither as passed nor as failed.
struct Skip : std::runtime_error {
    using std::runtime_error::runtime_error;
};
[[noreturn]] inline void skip(const std::string& reason) { throw Skip(reason); }

struct Test {
    const char* id;
    const char* note;
    void (*fn)();
};

inline std::vector<Test>& registry() {
    static std::vector<Test> r;
    return r;
}

struct Reg {
    Reg(const char* id, const char* note, void (*fn)()) { registry().push_back({id, note, fn}); }
};

inline std::string fmt(const char* f, double a, double b, double c, double d) {
    char buf[256];
    std::snprintf(buf, sizeof buf, f, a, b, c, d);
    return buf;
}

// |got - want| <= tol * |want|  (relative; want must be nonzero)
inline void rel(const char* what, double got, double want, double tol) {
    const double err = std::fabs(got - want) / std::fabs(want);
    if (!(err <= tol))
        throw Failure(std::string(what) + fmt(": got %.15g want %.15g rel err %.3g > %.1g", got, want, err, tol));
}

// |got - want| <= tol  (absolute)
inline void abs(const char* what, double got, double want, double tol) {
    const double err = std::fabs(got - want);
    if (!(err <= tol))
        throw Failure(std::string(what) + fmt(": got %.15g want %.15g abs err %.3g > %.1g", got, want, err, tol));
}

inline void check(bool cond, const char* expr, int line) {
    if (!cond) throw Failure(std::string("CHECK(") + expr + ") failed at line " + std::to_string(line));
}

inline int run_all() {
    int failed = 0, skipped = 0;
    for (const Test& t : registry()) {
        const std::string tag = std::string(t.id) + (t.note[0] ? std::string(" [") + t.note + "]" : "");
        try {
            t.fn();
            std::printf("%s PASS\n", tag.c_str());
        } catch (const Skip& s) {
            ++skipped;
            std::printf("%s SKIPPED (%s)\n", tag.c_str(), s.what());
        } catch (const Failure& f) {
            ++failed;
            std::printf("%s FAIL: %s\n", tag.c_str(), f.what());
        } catch (const std::exception& e) {
            ++failed;
            std::printf("%s FAIL: unexpected exception: %s\n", tag.c_str(), e.what());
        }
    }
    std::printf("-- %d passed, %d skipped, %d failed\n", static_cast<int>(registry().size()) - failed - skipped, skipped,
                failed);
    return failed ? 1 : 0;
}

inline const double kPi = 3.14159265358979323846;

}  // namespace tf

#define CHECK(c) tf::check((c), #c, __LINE__)
#define TF_CAT2(a, b) a##b
#define TF_CAT(a, b) TF_CAT2(a, b)
#define TEST_NOTE(id, note)                                                              \
    static void TF_CAT(tf_test_, __LINE__)();                                            \
    static const tf::Reg TF_CAT(tf_reg_, __LINE__)(id, note, TF_CAT(tf_test_, __LINE__)); \
    static void TF_CAT(tf_test_, __LINE__)()
#define TEST(id) TEST_NOTE(id, "")
