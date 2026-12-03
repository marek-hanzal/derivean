#pragma once

#include "sphere/type/IcoGrid.hpp"
#include "sphere/type/SphereDetail.hpp"

namespace derivean::sim {

std::shared_ptr<const SphereDetailGrid> makeSphereDetailGrid(std::shared_ptr<const IcoGrid> coarse);

TriangleSample sphereDetailAnchorAt(const SphereDetailGrid& grid, int32_t vertex);

int32_t coarseFaceOf(const IcoGrid& grid, const std::array<int32_t, 3>& vertices);

// Fine face IDs are 16 * coarse face ID + 4 * first child + second child.
std::array<int32_t, 3> sphereDetailFaceAt(const SphereDetailGrid& grid, int32_t face);

// The coarse sample must come from locateTriangle on this grid's coarse mesh.
// Pass coarseFace >= 0 (from locateTriangle's faceOut) to skip neighbor search.
TriangleSample locateSphereDetailTriangle(const SphereDetailGrid& grid, const TriangleSample& coarseSample,
                                          int32_t* faceOut = nullptr, int32_t coarseFace = -1);
int32_t locateSphereDetailVertex(const SphereDetailGrid& grid, geometry::Vec3 direction, int32_t hint = -1);

} // namespace derivean::sim
