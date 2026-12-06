#pragma once

#include "geometry/type/CubedSphere.hpp"
#include "geomorphology/type/CascadePipeline.hpp"
#include "geomorphology/type/CascadeTile.hpp"

#include <span>
#include <string_view>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::geomorphology {

// Precomputed per-node geometry and parent base buffers owned by one in-flight tile build.
struct CascadeBuildScratch {
    std::vector<geometry::Vec3> unitDirs;
    std::vector<double> boundaryMask; // C^1 flat-top interior weight in [0, 1], exact 0 on tile boundary & apron
    std::vector<double> cellSpacingM; // local geodesic node spacing (m) from spherical cardinal neighbors
    std::vector<double> baseBedrockM;
    std::vector<double> baseSedimentM;
    std::vector<double> baseWaterDepthM;
    std::vector<double> baseFreshwaterDepthM;
    std::vector<double> baseRiverDepthM;
    std::vector<double> baseIceThicknessM;
    std::vector<double> baseDischargeM3Yr;
    std::vector<CascadeLithology> baseLithology;
    bool hasExplicitStabilityNode{false};
};

// Extensible process kernel hook allowing downstream relief/glacial/coastal/volcanic modules
// (#15-#18) to bind custom refinement passes to node IDs in a compiled CascadePipeline.
using CascadePassFn = void (*)(CascadeTile& tile, const CascadeBuildScratch& scratch,
                               const CascadeBuildOptions& options, core::Workers* workers);

struct CascadePassBinding {
    std::string_view nodeId{};
    CascadePassFn fn{nullptr};
};

// Builds a root-tier (`Region`) tile strictly from `CascadeParentSource` (zero sibling reads).
CascadeTile buildCascadeRegionTile(geometry::TileKey key,
                                   const CascadeParentSource& source,
                                   const CascadeBuildOptions& options = {},
                                   const CompiledCascadePipeline* pipeline = nullptr,
                                   CascadeObserver* observer = nullptr,
                                   core::Workers* workers = nullptr,
                                   std::span<const CascadePassBinding> overrides = {});

// Builds a descendant (`Local` or `Site`) tile strictly top-down from its ancestor `parentTile`
// (plus `parentTile`'s 3D ECEF apron and fixed river crossing contracts; zero sibling reads).
CascadeTile buildCascadeChildTile(geometry::TileKey key,
                                  const CascadeTile& parentTile,
                                  const CascadeBuildOptions& options = {},
                                  const CompiledCascadePipeline* pipeline = nullptr,
                                  CascadeObserver* observer = nullptr,
                                  core::Workers* workers = nullptr,
                                  std::span<const CascadePassBinding> overrides = {});

} // namespace derivean::geomorphology
