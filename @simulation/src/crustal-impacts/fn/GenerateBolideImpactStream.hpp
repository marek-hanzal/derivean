#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Canonical non-zero seed shared identically across Deep-Time planetary bombardment and Day-Time live forecasting.
[[nodiscard]] inline constexpr std::uint64_t canonicalizeBombardmentSeed(std::uint64_t bombardmentSeed) noexcept {
    return bombardmentSeed != 0U ? bombardmentSeed : fallbackNonZeroBombardmentSeed;
}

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

// Exact-timestamp half-open [begin, end) bolide stream enumeration using exact 788,940,000,000 s integer bucket starts
// so sub-second Day-Time intervals at 100 Myr..4.568 Gyr retain exact query-independent identity without binary64 ULP
// collapse.
[[nodiscard]] std::vector<PhysicalBolideImpactEvent> generateBolideImpactStreamInExactWindow(
    std::uint64_t bombardmentSeed, std::int64_t beginWholeSeconds, double beginFractionalSeconds,
    std::int64_t endWholeSeconds, double endFractionalSeconds, double planetRadiusMeters,
    double escapeVelocityMetersPerSecond, const BolideSpeciesCatalog& speciesCatalog);

} // namespace derivean::simulation::crustalImpacts
