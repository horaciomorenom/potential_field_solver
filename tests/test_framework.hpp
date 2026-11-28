#pragma once
// ---------------------------------------------------------------------------
// Minimal dependency-free test harness.
//
// Why not doctest/Catch2: the project builds offline with only zlib/OpenMP and
// no test framework is available on the target machines. This header is small
// enough to audit in one sitting and the call sites are ordinary macros, so
// swapping in doctest later is mechanical.
//
// Macros always evaluate their condition -- never assert(), which -DNDEBUG
// strips from the default Release build.
//
//   PFS_TEST(suite, name) { ... }
//   PFS_CHECK(cond);  PFS_CHECK_MSG(cond, msg);  PFS_REQUIRE(cond);
//   PFS_CHECK_CLOSE(a, b, tol);   // relative OR absolute tolerance
//   PFS_CHECK_NEAR(a, b, tol);    // absolute tolerance
//   PFS_CHECK_LE(a, b); PFS_CHECK_GE(a, b);
//   PFS_CHECK_THROWS(expr); PFS_CHECK_THROWS_MSG(expr, substr);
//   PFS_FAIL(msg);
//
// A REQUIRE failure returns from the current test only; CHECK failures are
// recorded and the test continues.
// ---------------------------------------------------------------------------
#include <cmath>
#include <exception>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace pfstest {

struct TestCase {
  std::string suite;
  std::string name;
  std::function<void()> fn;
};

// Global registry of PFS_TEST cases (defined in test_main.cpp).
std::vector<TestCase> &registry();

struct Registrar {
  Registrar(const char *suite, const char *name, std::function<void()> fn) {
    registry().push_back({suite, name, std::move(fn)});
  }
};

// State for the test currently running.
struct Context {
  int failures = 0;
  std::string suite;
  std::string name;
};
Context &context();

void fail(const char *file, int line, const std::string &msg);

// Run every registered test whose suite matches `filter` ("" = all).
// Returns the total number of failed checks. list_only prints and returns 0.
int run_all(const std::string &filter, bool list_only);

inline bool close_enough(double a, double b, double tol) {
  const double diff = std::fabs(a - b);
  if (diff <= tol)
    return true;
  const double scale = std::fabs(a) > std::fabs(b) ? std::fabs(a) : std::fabs(b);
  return diff <= tol * scale;
}

} // namespace pfstest

#define PFS_TEST(suite, name)                                                  \
  static void pfs_test_##suite##_##name();                                     \
  static ::pfstest::Registrar pfs_reg_##suite##_##name(                        \
      #suite, #name, pfs_test_##suite##_##name);                               \
  static void pfs_test_##suite##_##name()

#define PFS_CHECK(cond)                                                        \
  do {                                                                         \
    if (!(cond))                                                               \
      ::pfstest::fail(__FILE__, __LINE__, "CHECK failed: " #cond);             \
  } while (0)

#define PFS_CHECK_MSG(cond, msg)                                               \
  do {                                                                         \
    if (!(cond)) {                                                             \
      std::ostringstream pfs_oss;                                              \
      pfs_oss << "CHECK failed: " #cond << " (" << msg << ")";                 \
      ::pfstest::fail(__FILE__, __LINE__, pfs_oss.str());                      \
    }                                                                          \
  } while (0)

#define PFS_REQUIRE(cond)                                                      \
  do {                                                                         \
    if (!(cond)) {                                                             \
      ::pfstest::fail(__FILE__, __LINE__, "REQUIRE failed: " #cond);           \
      return;                                                                  \
    }                                                                          \
  } while (0)

#define PFS_REQUIRE_MSG(cond, msg)                                             \
  do {                                                                         \
    if (!(cond)) {                                                             \
      std::ostringstream pfs_oss;                                              \
      pfs_oss << "REQUIRE failed: " #cond << " (" << msg << ")";               \
      ::pfstest::fail(__FILE__, __LINE__, pfs_oss.str());                      \
      return;                                                                  \
    }                                                                          \
  } while (0)

#define PFS_FAIL(msg) ::pfstest::fail(__FILE__, __LINE__, (msg))

#define PFS_CHECK_CLOSE(a, b, tol)                                             \
  do {                                                                         \
    const double pfs_a = (a);                                                  \
    const double pfs_b = (b);                                                  \
    if (!::pfstest::close_enough(pfs_a, pfs_b, (tol))) {                       \
      std::ostringstream pfs_oss;                                              \
      pfs_oss << "CHECK_CLOSE failed: " #a " = " << pfs_a << " vs " #b         \
              << " = " << pfs_b << " (tol " << (tol) << ")";                   \
      ::pfstest::fail(__FILE__, __LINE__, pfs_oss.str());                      \
    }                                                                          \
  } while (0)

#define PFS_CHECK_NEAR(a, b, tol)                                              \
  do {                                                                         \
    const double pfs_a = (a);                                                  \
    const double pfs_b = (b);                                                  \
    if (!(std::fabs(pfs_a - pfs_b) <= (tol))) {                                \
      std::ostringstream pfs_oss;                                              \
      pfs_oss << "CHECK_NEAR failed: " #a " = " << pfs_a << " vs " #b          \
              << " = " << pfs_b << " (tol " << (tol) << ")";                   \
      ::pfstest::fail(__FILE__, __LINE__, pfs_oss.str());                      \
    }                                                                          \
  } while (0)

#define PFS_CHECK_LE(a, b)                                                     \
  do {                                                                         \
    const double pfs_a = (a);                                                  \
    const double pfs_b = (b);                                                  \
    if (!(pfs_a <= pfs_b)) {                                                   \
      std::ostringstream pfs_oss;                                              \
      pfs_oss << "CHECK_LE failed: " #a " = " << pfs_a << " > " #b " = "       \
              << pfs_b;                                                        \
      ::pfstest::fail(__FILE__, __LINE__, pfs_oss.str());                      \
    }                                                                          \
  } while (0)

#define PFS_CHECK_GE(a, b)                                                     \
  do {                                                                         \
    const double pfs_a = (a);                                                  \
    const double pfs_b = (b);                                                  \
    if (!(pfs_a >= pfs_b)) {                                                   \
      std::ostringstream pfs_oss;                                              \
      pfs_oss << "CHECK_GE failed: " #a " = " << pfs_a << " < " #b " = "       \
              << pfs_b;                                                        \
      ::pfstest::fail(__FILE__, __LINE__, pfs_oss.str());                      \
    }                                                                          \
  } while (0)

#define PFS_CHECK_THROWS(expr)                                                 \
  do {                                                                         \
    bool pfs_threw = false;                                                    \
    try {                                                                      \
      (void)(expr);                                                            \
    } catch (...) {                                                            \
      pfs_threw = true;                                                        \
    }                                                                          \
    if (!pfs_threw)                                                            \
      ::pfstest::fail(__FILE__, __LINE__, "expected throw: " #expr);           \
  } while (0)

#define PFS_CHECK_NOTHROW(expr)                                                \
  do {                                                                         \
    try {                                                                      \
      (void)(expr);                                                            \
    } catch (const std::exception &pfs_e) {                                    \
      ::pfstest::fail(__FILE__, __LINE__,                                      \
                      std::string("unexpected throw: ") + pfs_e.what() +       \
                          " from: " #expr);                                    \
    } catch (...) {                                                            \
      ::pfstest::fail(__FILE__, __LINE__, "unexpected non-std throw from: " #expr); \
    }                                                                          \
  } while (0)

#define PFS_CHECK_THROWS_MSG(expr, substr)                                     \
  do {                                                                         \
    bool pfs_threw = false;                                                    \
    bool pfs_match = false;                                                    \
    try {                                                                      \
      (void)(expr);                                                            \
    } catch (const std::exception &pfs_e) {                                    \
      pfs_threw = true;                                                        \
      pfs_match =                                                              \
          std::string(pfs_e.what()).find(substr) != std::string::npos;         \
    } catch (...) {                                                            \
      pfs_threw = true;                                                        \
    }                                                                          \
    if (!pfs_threw) {                                                          \
      ::pfstest::fail(__FILE__, __LINE__, "expected throw: " #expr);           \
    } else if (!pfs_match) {                                                   \
      ::pfstest::fail(__FILE__, __LINE__,                                      \
                      std::string("throw message did not contain \"") +        \
                          (substr) + "\" for: " #expr);                        \
    }                                                                          \
  } while (0)
