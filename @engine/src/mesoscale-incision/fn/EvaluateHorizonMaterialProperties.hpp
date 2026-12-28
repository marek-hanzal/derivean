#pragma once

#include "brittle-discontinuity/schema/StructuralFieldEvaluation.hpp"
#include "mesoscale-incision/schema/EvaluatedHorizonProperties.hpp"
#include "mesoscale-incision/schema/StratifiedHorizonDescriptor.hpp"
#include "mesoscale-incision/schema/StratifiedHorizonProfile.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::mesoscaleIncision {

// Computes bulk horizon thickness [m] from conserved constituent masses per area and porosity fraction.
[[nodiscard]] double computeStratifiedHorizonThicknessMeters(const StratifiedHorizonDescriptor& horizon) noexcept;

// Evaluates uniform data-driven physical, mechanical, Kozeny-Carman porous matrix permeability, and Snow (1969)
// parallel-plate fracture permeability for a single stratigraphic horizon (zero material-specific branches).
[[nodiscard]] EvaluatedHorizonProperties evaluateStratifiedHorizonProperties(
    const StratifiedHorizonDescriptor& horizon, const glm::dvec3& beddingNormalUnit, const glm::dvec3& strikeUnit,
    double signedHorizontalConvergencePerSecond, double additionalBrittleDamageFraction,
    double additionalCementationFraction, double carrierFluidDensityKilogramsPerCubicMeter,
    double carrierFluidDynamicViscosityPascalSeconds, double surfaceGravityMetersPerSecondSquared) noexcept;

// Applies solidified cross-cutting intrusion occupancy override uniformly to both mechanical erodibility/competence
// and low-permeability hydraulic barrier sealing.
void applyIntrusionMaterialOverride(EvaluatedHorizonProperties& properties, double intrusionOccupancyFraction,
                                    double carrierFluidDensityKilogramsPerCubicMeter,
                                    double carrierFluidDynamicViscosityPascalSeconds,
                                    double surfaceGravityMetersPerSecondSquared) noexcept;

// Resolves which 3D deformed stratigraphic horizon is exposed at (localEastMeters, localNorthMeters, elevationMeters)
// after applying full 3D structural discontinuity displacement (horizontal + vertical), Biot folding, cross-cutting
// intrusion baking/sealing, and regional bedding dip. Optionally writes the active horizon index and vertical distance
// downward to its basal contact.
[[nodiscard]] EvaluatedHorizonProperties sampleExposedHorizonAtElevation(
    const StratifiedHorizonProfile& profile, double localEastMeters, double localNorthMeters, double elevationMeters,
    const brittleDiscontinuity::StructuralFieldEvaluation& structuralEvaluation, const glm::dvec3& eastUnitDirection,
    const glm::dvec3& northUnitDirection, const glm::dvec3& beddingNormalUnit, const glm::dvec3& strikeUnit,
    double signedHorizontalConvergencePerSecond, double carrierFluidDensityKilogramsPerCubicMeter,
    double carrierFluidDynamicViscosityPascalSeconds, double surfaceGravityMetersPerSecondSquared,
    std::uint32_t* outHorizonIndex, double* outDistanceToLowerContactMeters) noexcept;

} // namespace derivean::engine::mesoscaleIncision
