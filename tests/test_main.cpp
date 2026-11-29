// ---------------------------------------------------------------------------
// Test runner entry point. Holds the registry and failure context declared in
// test_framework.hpp, and implements main().
//
//   pfs_tests                 run every suite
//   pfs_tests --suite greens  run one suite
//   pfs_tests --list          list registered tests
// ---------------------------------------------------------------------------
#include "test_framework.hpp"

#include <Kokkos_Core.hpp>
#include <cstring>

namespace pfstest {

std::vector<TestCase> &registry() {
  static std::vector<TestCase> r;
  return r;
}

Context &context() {
  static Context c;
  return c;
}

void fail(const char *file, int line, const std::string &msg) {
  ++context().failures;
  std::cerr << "    FAIL " << context().suite << "." << context().name << "  "
            << file << ":" << line << "\n      " << msg << "\n";
}

int run_all(const std::string &filter, bool list_only) {
  int failed_tests = 0;
  int ran = 0;

  for (const TestCase &tc : registry()) {
    if (!filter.empty() && tc.suite != filter)
      continue;
    if (list_only) {
      std::cout << tc.suite << "." << tc.name << "\n";
      continue;
    }

    context().failures = 0;
    context().suite = tc.suite;
    context().name = tc.name;
    ++ran;

    try {
      tc.fn();
    } catch (const std::exception &e) {
      // An exception escaping a test is a failure of that test (REQUIRE and
      // CHECK only record; they do not unwind).
      ++context().failures;
      std::cerr << "    FAIL " << tc.suite << "." << tc.name
                << "  uncaught exception: " << e.what() << "\n";
    } catch (...) {
      ++context().failures;
      std::cerr << "    FAIL " << tc.suite << "." << tc.name
                << "  uncaught non-std exception\n";
    }

    if (context().failures == 0) {
      std::cout << "  ok   " << tc.suite << "." << tc.name << "\n";
    } else {
      ++failed_tests;
      std::cout << "  FAIL " << tc.suite << "." << tc.name << "  ("
                << context().failures << " check"
                << (context().failures == 1 ? "" : "s") << ")\n";
    }
  }

  if (list_only)
    return 0;

  if (filter.empty() || ran == 0) {
    std::cout << "\n" << (ran - failed_tests) << "/" << ran
              << " tests passed\n";
  }
  if (ran == 0 && !filter.empty()) {
    std::cerr << "no tests matched suite \"" << filter << "\"\n";
    return 1;
  }
  return failed_tests;
}

} // namespace pfstest

int main(int argc, char **argv) {
  Kokkos::ScopeGuard kokkos(argc, argv);
  std::string suite;
  bool list = false;

  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--suite") == 0 && i + 1 < argc) {
      suite = argv[++i];
    } else if (std::strcmp(argv[i], "--list") == 0) {
      list = true;
    } else if (std::strcmp(argv[i], "--help") == 0) {
      std::cout << "usage: pfs_tests [--suite NAME] [--list]\n";
      return 0;
    } else {
      std::cerr << "unknown argument: " << argv[i] << "\n";
      return 2;
    }
  }

  return pfstest::run_all(suite, list);
}
