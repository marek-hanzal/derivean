#pragma once

#include "geometry/type/Vec3.hpp"
#include "terrain/type/StructuralContract.hpp"
#include "terrain/type/TerrainContext.hpp"

#include <cstdint>

namespace derivean::grid { struct TriangleSample; }

namespace derivean::terrain {

// Lock-free query returning the L5 structural/kinematic contract at `unitDir` on S^2
// for downstream Phase 2 finer-layer generators (#14, #15, #18, #20).
StructuralContract sampleStructuralContract(const TerrainContext& ctx, geometry::Vec3 unitDir,
                                            int32_t* cellHint = nullptr);
StructuralContract sampleStructuralContract(const TerrainContext& ctx, const grid::TriangleSample& tri,
                                            geometry::Vec3 unitDir);

} // namespace derivean::terrain
