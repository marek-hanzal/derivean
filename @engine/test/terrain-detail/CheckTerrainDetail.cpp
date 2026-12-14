#include "CheckTerrainDetail.hpp"
#include "TerrainControls.hpp"
#include <cstdio>

namespace derivean::engine::test {
bool checkTerrainDetail() try {
    terrainChecks::checkBoundary();
    terrainChecks::checkRevisions();
    terrainChecks::checkSelection();
    terrainChecks::checkMotion();
    terrainChecks::checkSurfaceTile();
    std::puts("S10c | 3D terrain coverage PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S10c | 3D terrain coverage FAIL | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
