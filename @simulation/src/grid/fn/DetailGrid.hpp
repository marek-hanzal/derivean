#pragma once

#include "grid/type/DetailGrid.hpp"
#include "grid/type/IcoGrid.hpp"

namespace derivean::grid {

std::shared_ptr<const DetailGrid> makeDetailGrid(std::shared_ptr<const IcoGrid> coarse);

TriangleSample detailAnchorAt(const DetailGrid& grid, int32_t vertex);

int32_t coarseFaceOf(const IcoGrid& grid, const std::array<int32_t, 3>& vertices);

// Fine face IDs are 16 * coarse face ID + 4 * first child + second child.
std::array<int32_t, 3> detailFaceAt(const DetailGrid& grid, int32_t face);

// The coarse sample must come from locateTriangle on this grid's coarse mesh.
// Pass coarseFace >= 0 (from locateTriangle's faceOut) to skip neighbor search.
TriangleSample locateDetailTriangle(const DetailGrid& grid, const TriangleSample& coarseSample,
                                    int32_t* faceOut = nullptr, int32_t coarseFace = -1);
int32_t locateDetailVertex(const DetailGrid& grid, geometry::Vec3 direction, int32_t hint = -1);

} // namespace derivean::grid
