#pragma once

#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Resolves primitive chondritic silicate and dense metallic iron projectile species strictly from EOS metadata
// (zero hardcoded species names or enum checks).
[[nodiscard]] BolideSpeciesCatalog resolveBolideSpeciesCatalog(
    std::span<const thermodynamics::ComponentLaw> laws) noexcept;

// Generates the exact chronologically sorted stream of incoming physical bolides arriving in the half-open absolute
// physical time interval [beginSeconds, endSeconds). Uses fixed 25 kyr absolute-time buckets seeded solely from
// (bombardmentSeed, bucketIndex) so any subdivision of [beginSeconds, endSeconds) produces the exact bitwise-identical
// set of incoming bolide events (independent of step size, step count, or save/load boundaries).
// Exported cleanly for both Deep-Time crustal evolution and Day-Time 3D voxel bolide delivery (Phase 4G-5).
[[nodiscard]] std::vector<PhysicalBolideImpactEvent> generateBolideImpactStream(
    std::uint64_t bombardmentSeed, double beginSeconds, double endSeconds, double planetRadiusMeters,
    double escapeVelocityMetersPerSecond, const BolideSpeciesCatalog& speciesCatalog);

} // namespace derivean::simulation::crustalImpacts
