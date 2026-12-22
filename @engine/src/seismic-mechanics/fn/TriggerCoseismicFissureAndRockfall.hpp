#pragma once

#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "seismic-mechanics/schema/SubsurfaceMeltDonorReservoir.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <optional>
#include <unordered_map>
#include <vector>

namespace derivean::engine::seismicMechanics {

// Computes Newmark (1965) / Jibson (2011) critical yield acceleration ratio a_c / g including cohesive rock-slope
// resistance: (tan(phi) - tan(beta)) * cos(beta) + c_eff / (rho * g * slabThickness * cos(beta)).
// Reduces identically to cohesionless Newmark when effectiveCohesionPascals <= 0.
[[nodiscard]] double computeNewmarkCriticalAccelerationRatio(double slopeAngleRadians,
                                                             double internalFrictionCoefficient,
                                                             double effectiveCohesionPascals = 0.0,
                                                             double rockDensityKilogramsPerCubicMeter = 2'900.0,
                                                             double surfaceGravityMetersPerSecondSquared = 9.81,
                                                             double slabThicknessMeters = 2.5) noexcept;

// Computes planform floor area [m^2] of a brittle ground fissure (main cleft + branch) for conserved melt budgeting.
[[nodiscard]] double computeBrittleFissureFloorAreaSquareMeters(double momentMagnitude) noexcept;

// Withdraws a conserved finite mass, volume, and enthalpy budget from the ruptured physical L_surface cell's
// subsurface melt donor ledger, depleting remaining inventory monotonically down to exact 0.0 exhaustion.
[[nodiscard]] ConservedFissureMeltTransaction withdrawSubsurfaceMeltFromDonorLedger(
    std::unordered_map<std::uint32_t, SubsurfaceMeltDonorReservoir>& donorLedger,
    const AuthoritativeMeltAvailabilitySample& meltAvailability, double fissureFloorAreaSquareMeters);

// Atomically restores an unaccepted ConservedFissureMeltTransaction back into its donor reservoir, clamped at
// initial reservoir capacity so zero subsurface volume, mass, or enthalpy is lost on rejected placement.
void rollbackSubsurfaceMeltToDonorLedger(std::unordered_map<std::uint32_t, SubsurfaceMeltDonorReservoir>& donorLedger,
                                         const ConservedFissureMeltTransaction& transaction);

// Builds a permanent 0.25 m brittle ground fissure at centerDirectionUnit with strictly material-first melt gating.
// When conservedMeltTransaction is provided, emergent melt fill depth and temperature derive strictly from it.
[[nodiscard]] PersistentSeismicFissureEdit buildBrittleSeismicFissureEdit(
    std::uint64_t eventIdentifier, const surfaceBolides::ExactBolideTimestamp& ruptureTimestamp,
    const glm::dvec3& centerDirectionUnit, const glm::dvec3& strikeAxisUnit, double planetRadiusMeters,
    double momentMagnitude, const LocalCrustalElasticProperties& elasticProperties,
    const AuthoritativeMeltAvailabilitySample& meltAvailability,
    const ConservedFissureMeltTransaction* conservedMeltTransaction = nullptr) noexcept;

// Returns continuous [0, 1] atmospheric dust-suspension factor; strictly 0.0 below sub-millibar ballistic settling
// (atmosphericDustSuspensionFactor <= minimumAtmosphericDustSuspensionFactor, ~1.5 mbar).
[[nodiscard]] inline double computeNormalizedAtmosphericDustSuspensionFactor(double atmosphericPressureScale) noexcept {
    const double safePressureScale =
        std::isfinite(atmosphericPressureScale) ? std::max(atmosphericPressureScale, 0.0) : 0.0;
    const double atmosphericDustSuspensionFactor =
        std::clamp(safePressureScale / fullAtmosphericDustSuspensionPressureScale, 0.0, 1.0);
    if (!(atmosphericDustSuspensionFactor > minimumAtmosphericDustSuspensionFactor)) {
        return 0.0;
    }
    return (atmosphericDustSuspensionFactor - minimumAtmosphericDustSuspensionFactor) /
           (1.0 - minimumAtmosphericDustSuspensionFactor);
}

// Builds a 3D volumetric plume descriptor for a live bolide impact (plasma core + 45 deg Maxwell dust curtain).
[[nodiscard]] VolumetricPlumeInstance buildImpactVolumetricPlumeInstance(
    const surfaceBolides::UpcomingBolideForecast& forecast, const glm::dvec3& impactGroundWorldPositionMeters,
    const glm::vec3& targetMatteAlbedoRgb, double peakShockTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double atmosphericPressureScale, bool hitMobileLiquid) noexcept;

// Builds a 3D volumetric dust/vapor plume descriptor for a newly opened brittle ground fissure.
[[nodiscard]] VolumetricPlumeInstance buildFissureVolumetricPlumeInstance(const PersistentSeismicFissureEdit& fissure,
                                                                          const glm::dvec3& groundWorldPositionMeters,
                                                                          double surfaceGravityMetersPerSecondSquared,
                                                                          double atmosphericPressureScale) noexcept;

// Outcome of a coseismic Newmark (1965) sliding-block mountain rockfall detachment scan.
struct CoseismicRockfallSpawnResult {
    bool triggered = false;
    PersistentRockfallCarveEdit carveEdit{};
    std::vector<surfaceBolides::ActiveBallisticEjectaVoxel> detachedBoulders;
    VolumetricPlumeInstance dustPlume{};
    double totalCarvedVolumeCubicMeters = 0.0;
    double totalDetachedBoulderVolumeCubicMeters = 0.0;
    double triggerCliffSlopeDegrees = 0.0;
};

// Scans solid steep slopes (>= 32 deg) near searchCenterDirectionUnit, checks Newmark a_PGA / g > a_c / g,
// carves exact cliff-lip volume, and launches zero-rotation 0.25 m grid-aligned ballistic rockfall boulders onto
// pre-computed angle-of-repose (<= 36 deg) talus landing cells with strict volume conservation.
[[nodiscard]] CoseismicRockfallSpawnResult triggerCoseismicNewmarkRockfall(
    std::uint64_t eventIdentifier, std::uint64_t planetSeed,
    const surfaceBolides::ExactBolideTimestamp& triggerTimestamp, const glm::dvec3& searchCenterDirectionUnit,
    double peakGroundAccelerationMetersPerSecondSquared, double planetRadiusMeters,
    double surfaceGravityMetersPerSecondSquared, double atmosphericPressureScale,
    const LocalCrustalElasticProperties& elasticProperties, const surfaceExplorer::SurfaceRelief& relief,
    double searchRadiusMeters = 80.0);

} // namespace derivean::engine::seismicMechanics
