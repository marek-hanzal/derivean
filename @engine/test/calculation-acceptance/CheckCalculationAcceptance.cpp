#include "CheckCalculationAcceptance.hpp"
#include <cstdio>
#include <exception>

namespace derivean::engine::test {
namespace contacts {
void checkContacts();
}

void checkWakeRoutes();
void checkWakeCycles();
void checkWakeFrames();
void checkShortEvents();
void checkSteps();

bool checkCalculationAcceptance() try {
    contacts::checkContacts();
    checkWakeRoutes();
    checkWakeCycles();
    checkWakeFrames();
    checkShortEvents();
    checkSteps();
    std::puts(
        "S03 | contacts, timed withdrawals, nested wakes, cycles and frames, 40-tick reference, feedback, retry, jumps "
        "and resume PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S03 acceptance failed: %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
