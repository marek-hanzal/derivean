#pragma once

#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <optional>
#include <span>
#include <vector>

namespace derivean::simulation::history {
class CausalHistoryLedger;
} // namespace derivean::simulation::history

namespace derivean::engine::surfaceBolides {

struct LiveBolideImpactEventRecord {
    UpcomingBolideForecast forecast{};
    glm::dvec3 impactGroundWorldPositionMeters{0.0, 0.0, 0.0};
    double ambientTemperatureKelvin = 290.0;
    double peakShockTemperatureKelvin = 1900.0;
    double shockThermalEnergyJoules = 0.0;
    double localMobileFluidDepthMeters = 0.0;
    glm::vec3 targetMatteAlbedoRgb{0.14f, 0.13f, 0.12f};
    bool hitMobileLiquidSurface = false;
    std::optional<PersistentBolideCraterEdit> craterEdit{};
};

// Mass- and thermal-energy-conserving packet emitted when a flying ballistic ejecta voxel lands into liquid.
// The originating ejecta stays owned in LiveSurfaceBolideSystem::ejectaVoxels (pendingLiquidAbsorption == true)
// until resolveLandedLiquidEjectaHandoff confirms absorption by an active flow tile or falls back to solid deposition.
struct LandedLiquidEjectaPacket {
    std::size_t ejectaVoxelIndex = 0U;
    glm::dvec3 landingDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 impactVelocityWorldMetersPerSecond{0.0, 0.0, 0.0};
    double volumeCubicMeters = 0.0;
    double massKilograms = 0.0;
    double temperatureKelvin = 1200.0;
    double specificHeatJoulesPerKilogramKelvin = 1200.0;
    double densityKilogramsPerCubicMeter = 2950.0;
    double impactSpeedMetersPerSecond = 0.0;
};

struct LiveSurfaceBolideStepOutcome {
    bool craterLedgerChanged = false;
    bool thermalCoolingBucketChanged = false;
    std::vector<PersistentBolideCraterEdit> newlyImpactedCraters;
    std::vector<LiveBolideImpactEventRecord> newlyImpactedEvents;
    std::vector<LandedLiquidEjectaPacket> landedIntoLiquidEjecta;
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

// Ensures a specific forecasted bolide is tracked as an active non-rotating grid-aligned approaching 3D cluster.
void activateIncomingBolideForForecast(LiveSurfaceBolideSystem& system, const UpcomingBolideForecast& forecast,
                                       const surfaceExplorer::SurfaceRelief& relief,
                                       double atmosphericPressureScale = 0.0,
                                       bool allowNonBlockingReliefFallback = false);

// Advances incoming 3D bolides strictly within the observer's 250 km horizon (or forcedWatchEventIdentifier), commits
// permanent 0.25 m crater excavations at T = 0, spawns pre-targeted grid-aligned ballistic ejecta, advances flight in
// closed form with ZERO per-frame terrain queries, and permanently commits landed voxels into LiveBolideCraterLedger.
[[nodiscard]] LiveSurfaceBolideStepOutcome advanceLiveSurfaceBolideSystem(
    LiveSurfaceBolideSystem& system, const ExactBolideTimestamp& targetTimestamp,
    const surfaceExplorer::SurfaceRelief& relief,
    const simulation::crustalImpacts::LocalImpactTargetProperties& defaultTarget,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog, const glm::dvec3& observerDirectionUnit,
    double atmosphericPressureScale = 0.0, std::uint64_t forcedWatchEventIdentifier = 0U,
    simulation::history::CausalHistoryLedger* historyLedger = nullptr);

// Finalizes ownership handoff for landed liquid ejecta emitted by advanceLiveSurfaceBolideSystem: erases packets
// absorbed by an active wet LocalSurfaceFlowPatch and conservatively commits every unabsorbed packet into
// LiveBolideCraterLedger::depositedVoxelPatches so zero mass or volume is ever dropped.
void resolveLandedLiquidEjectaHandoff(LiveSurfaceBolideSystem& system,
                                      std::span<const LandedLiquidEjectaPacket> landedPackets,
                                      std::span<const std::uint8_t> absorbedByFlowPatch, bool& craterLedgerChangedOut,
                                      simulation::history::CausalHistoryLedger* historyLedger = nullptr);

// Finds the closest active inbound bolide within the warning window and 50 km of the observer for the 3D HUD pill.
[[nodiscard]] std::optional<ActiveInboundBolideWarning> findNearbyInboundBolideWarning(
    const LiveSurfaceBolideSystem& system, const glm::dvec3& observerDirectionUnit) noexcept;

} // namespace derivean::engine::surfaceBolides
