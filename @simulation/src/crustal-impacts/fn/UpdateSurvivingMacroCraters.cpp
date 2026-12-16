#include "crustal-impacts/fn/UpdateSurvivingMacroCraters.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {

std::vector<ImpactCraterRecord> updateSurvivingMacroCraters(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                            const CrustalImpactEvolutionInputs& inputs,
                                                            const std::vector<ImpactCraterRecord>& priorMacroCraters) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    std::vector<ImpactCraterRecord> retainedMacroCraters;
    retainedMacroCraters.reserve(priorMacroCraters.size() + 256U);

    for (ImpactCraterRecord crater : priorMacroCraters) {
        if (!(crater.rimRadiusMeters > 0.0F) || crater.hostCellIndex >= cellCount) {
            continue;
        }
        std::uint32_t hostCell = crater.hostCellIndex;
        const double velocityEast = hostCell < inputs.plateVelocityEastMetersPerSecond.size()
                                        ? static_cast<double>(inputs.plateVelocityEastMetersPerSecond[hostCell])
                                        : 0.0;
        const double velocityNorth = hostCell < inputs.plateVelocityNorthMetersPerSecond.size()
                                         ? static_cast<double>(inputs.plateVelocityNorthMetersPerSecond[hostCell])
                                         : 0.0;
        if (velocityEast != 0.0 || velocityNorth != 0.0) {
            const core::Vector3Double currentDirection{static_cast<double>(crater.centerDirectionX),
                                                       static_cast<double>(crater.centerDirectionY),
                                                       static_cast<double>(crater.centerDirectionZ)};
            const core::Vector3Double displacement = core::addVectors(
                core::scaleVector(surfaceGrid.cellEastTangents[hostCell],
                                  (velocityEast * inputs.stepDurationSeconds) / inputs.planetRadiusMeters),
                core::scaleVector(surfaceGrid.cellNorthTangents[hostCell],
                                  (velocityNorth * inputs.stepDurationSeconds) / inputs.planetRadiusMeters));
            const core::Vector3Double advected =
                core::normalizeVector(core::addVectors(currentDirection, displacement));
            crater.centerDirectionX = static_cast<float>(advected.coordinateX);
            crater.centerDirectionY = static_cast<float>(advected.coordinateY);
            crater.centerDirectionZ = static_cast<float>(advected.coordinateZ);
            hostCell = locateNearestVoronoiCellFromHint(surfaceGrid, advected, hostCell);
            crater.hostCellIndex = hostCell;
        }

        const double hostSkinKelvin = hostCell < inputs.surfaceSkinTemperatureKelvin.size()
                                          ? static_cast<double>(inputs.surfaceSkinTemperatureKelvin[hostCell])
                                          : 300.0;
        const double hostSolidusKelvin = hostCell < inputs.structuralCrustSolidusTemperatureKelvin.size()
                                             ? std::max(inputs.structuralCrustSolidusTemperatureKelvin[hostCell], 500.0)
                                             : 1320.0;
        if (!(hostSkinKelvin < hostSolidusKelvin)) {
            continue;
        }

        const double depositedFluidMeters =
            hostCell < inputs.stepDepositedSurfaceFluidThicknessMeters.size()
                ? std::max(static_cast<double>(inputs.stepDepositedSurfaceFluidThicknessMeters[hostCell]), 0.0)
                : 0.0;
        crater.burialFillMeters += static_cast<float>(depositedFluidMeters);

        const double strainRate =
            hostCell < inputs.strainRateInvariantPerSecond.size()
                ? std::max(static_cast<double>(inputs.strainRateInvariantPerSecond[hostCell]), 0.0)
                : 0.0;
        const double damage = hostCell < inputs.plasticDamage.size()
                                  ? std::clamp(static_cast<double>(inputs.plasticDamage[hostCell]), 0.0, 1.0)
                                  : 0.0;
        const double sizeResistance =
            std::pow(2000.0 / std::max(static_cast<double>(crater.rimRadiusMeters), 2000.0), 0.35);
        const double degradationDelta = sizeResistance * (strainRate * inputs.stepDurationSeconds) *
                                        (1.0 + 1.5 * damage) / craterTectonicDegradationStrainScale;
        crater.degradationFraction = static_cast<float>(std::clamp(
            static_cast<double>(crater.degradationFraction) + degradationDelta, 0.0, maximumCraterDegradationFraction));

        const double retentionScale = std::max(1.0 - 0.85 * static_cast<double>(crater.degradationFraction), 0.0);
        const double survivingRelief =
            (static_cast<double>(crater.excavationDepthMeters) + static_cast<double>(crater.rimHeightMeters)) *
            retentionScale;
        if (static_cast<double>(crater.burialFillMeters) < survivingRelief) {
            retainedMacroCraters.push_back(crater);
        }
    }
    return retainedMacroCraters;
}

void pruneMacroCratersToRetentionBound(std::vector<ImpactCraterRecord>& macroCratersInOut) {
    if (macroCratersInOut.size() <= maximumSurvivingMacroCraterCount) {
        return;
    }
    const auto retentionScore = [](const ImpactCraterRecord& record) noexcept {
        const double freshness = std::max(1.0 - 0.85 * static_cast<double>(record.degradationFraction), 0.05);
        return static_cast<double>(record.rimRadiusMeters) * freshness;
    };
    std::ranges::stable_sort(macroCratersInOut,
                             [&](const ImpactCraterRecord& left, const ImpactCraterRecord& right) noexcept {
                                 return retentionScore(left) > retentionScore(right);
                             });
    macroCratersInOut.resize(maximumSurvivingMacroCraterCount);
}

} // namespace derivean::simulation::crustalImpacts
