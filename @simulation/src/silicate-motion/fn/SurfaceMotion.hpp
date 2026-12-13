#pragma once
#include "interior/fn/ShellGeometry.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "silicate-motion/fn/FlowGrid.hpp"
#include "silicate-motion/fn/ReferenceProfile.hpp"
#include "world-body/fn/Surface.hpp"

namespace derivean::simulation::motion {

// A distant column can extend the height range of the strip walk. A wall
// left intact by both neighbors must still use the same pressure and metric.
inline bool alignedSide(Transport& transport, const FlowSide& side, FlowCell& left, FlowCell& right,
                        const interior::MantleShell& shell, double seconds) {
    const double inner = shell.innerRadiusMeters, outer = shell.outerRadiusMeters;
    const double span = (outer - inner) * (outer + inner);
    return transportAcross(transport, left, right, side.normal, seconds * span * side.areaPerSquaredRadiusDifference,
                           shell.sampleRadiusMeters * side.angularDistance, shell.samplePressurePascals, 0., 0., 0., 0.,
                           side.leftSide, side.rightSide);
}

bool surfaceSide(const planet::PlanetMaterials& materials, Transport& transport, const FlowSide& side,
                 std::span<const ReferenceLayer> moving, double seconds);
bool moveSurface(planet::PlanetMaterials& materials, world::MaterialInventory& inventory, FlowCell& cell,
                 std::span<const ReferenceLayer> profile, std::size_t index, double seconds);
} // namespace derivean::simulation::motion
