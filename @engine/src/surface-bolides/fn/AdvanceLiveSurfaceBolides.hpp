#pragma once

#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <optional>
#include <vector>

namespace derivean::engine::surfaceBolides {

struct LiveSurfaceBolideStepOutcome {
    bool craterLedgerChanged = false;
    bool thermalCoolingBucketChanged = false;
    std::vector<PersistentBolideCraterEdit> newlyImpactedCraters;
};

// Synchronizes live bolide system identity and physical clock (resetting cleanly if planet run or matter revision
// changes, or clearing stale transient flight when clock jumps backward or across large skips).
void synchronizeLiveSurfaceBolideSystem(LiveSurfaceBolideSystem& system, std::uint64_t runIdentity,
                                        std::uint64_t matterRevision, std::uint64_t planetSeed,
                                        double planetRadiusMeters, double surfaceGravityMetersPerSecondSquared,
                                        double escapeVelocityMetersPerSecond,
                                        const ExactBolideTimestamp& currentTimestamp);

// Evaluates exact gravitational ballistic position of an approaching bolide at timestamp so that
// position(impactTimestamp) == impactGroundWorldPositionMeters identically (< 1e-6 m arrival error).
[[nodiscard]] glm::dvec3 evaluateIncomingBolideWorldPositionMeters(
    const ActiveIncomingBolide& bolide, const ExactBolideTimestamp& timestamp,
    double surfaceGravityMetersPerSecondSquared) noexcept;

// Ensures a specific forecasted bolide is tracked as an active approaching 3D cluster when within the 60 s window.
void activateIncomingBolideForForecast(LiveSurfaceBolideSystem& system, const UpcomingBolideForecast& forecast,
                                       const surfaceExplorer::SurfaceRelief& relief,
                                       double atmosphericPressureScale = 0.0);

// Advances incoming 3D bolides, commits permanent 0.25 m crater excavations at T = 0, spawns ballistic 3D ejecta,
// integrates ejecta gravity/cooling/settling, and updates the immutable cooling crater ledger.
[[nodiscard]] LiveSurfaceBolideStepOutcome advanceLiveSurfaceBolideSystem(
    LiveSurfaceBolideSystem& system, const ExactBolideTimestamp& targetTimestamp,
    const surfaceExplorer::SurfaceRelief& relief,
    const simulation::crustalImpacts::LocalImpactTargetProperties& defaultTarget,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog, double atmosphericPressureScale = 0.0);

// Finds the closest active inbound bolide within 60 s of impact and 50 km of the observer for the 3D HUD pill.
[[nodiscard]] std::optional<ActiveInboundBolideWarning> findNearbyInboundBolideWarning(
    const LiveSurfaceBolideSystem& system, const glm::dvec3& observerDirectionUnit) noexcept;

} // namespace derivean::engine::surfaceBolides
