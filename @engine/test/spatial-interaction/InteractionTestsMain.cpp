#include "MechanicsChecks.hpp"

#include <array>
#include <cstddef>
#include <cstdio>
#include <exception>

int main() try {
    using namespace derivean::engine::test::interaction;
    constexpr std::array checks{checkMechanics};
    std::size_t passed = 0;
    for (const auto check : checks) {
        if (check()) {
            ++passed;
        }
    }
    std::printf("spatial interaction | %zu/%zu groups passed\n", passed, checks.size());
    return passed == checks.size() ? 0 : 1;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "spatial interaction failed | %s\n", failure.what());
    return 1;
}
