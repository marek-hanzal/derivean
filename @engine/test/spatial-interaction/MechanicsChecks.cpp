#include "MechanicsChecks.hpp"

#include "MechanicsMotion.hpp"
#include "MechanicsPressure.hpp"
#include <cstdio>
#include <exception>

namespace derivean::engine::test::interaction {
bool checkMechanics() try {
    checkMechanicsPressure();
    checkMechanicsMotion();
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "spatial interaction mechanics | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::interaction
