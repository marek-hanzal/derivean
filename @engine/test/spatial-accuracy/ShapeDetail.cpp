#include "ShapeDetail.hpp"

#include <cstdio>
#include <exception>

namespace derivean::engine::test::spatialAccuracy {
void checkShapeDetailSphere();
void checkShapeDetailLayers();

bool checkSpatialShapeDetail() try {
    checkShapeDetailSphere();
    checkShapeDetailLayers();
    return true;
} catch (const std::exception& error) {
    std::fprintf(stderr, "S09d shape control: %s\n", error.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
