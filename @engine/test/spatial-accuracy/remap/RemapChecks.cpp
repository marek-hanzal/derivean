#include "RemapChecks.hpp"

#include "RemapControls.hpp"
#include <cstdio>
#include <exception>

namespace derivean::engine::test::spatialAccuracy {
bool checkRemap() try {
    remap::checkRotation();
    remap::checkThinLayerAndGap();
    remap::checkOverhang();
    remap::checkTransaction();
    remap::checkShiftedSupport();
    std::puts("S09e remap controls passed");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09e remap controls failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
