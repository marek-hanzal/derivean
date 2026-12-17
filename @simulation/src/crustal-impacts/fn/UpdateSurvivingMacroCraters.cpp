#include "crustal-impacts/fn/UpdateSurvivingMacroCraters.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {
namespace {

[[nodiscard]] double computeResidualCraterReliefMeters(const ImpactCraterRecord& record) noexcept {
    const double retentionScale =
        std::max(1.0 - 0.85 * std::clamp(static_cast<double>(record.degradationFraction), 0.0, 1.0), 0.0);
    const double totalRelief =
        (static_cast<double>(record.excavationDepthMeters) + static_cast<double>(record.rimHeightMeters)) *
        retentionScale;
    return std::max(0.0, totalRelief - std::max(static_cast<double>(record.burialFillMeters), 0.0));
}

} // namespace

history::PagedHistoryChannel<ImpactCraterRecord> updateSurvivingMacroCraters(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const CrustalImpactEvolutionInputs& inputs,
    const history::PagedHistoryChannel<ImpactCraterRecord>& priorMacroCraters) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    history::PagedHistoryChannel<ImpactCraterRecord> retainedMacroCraters{};

    for (std::size_t craterIndex = 0U; craterIndex < priorMacroCraters.size(); ++craterIndex) {
        ImpactCraterRecord crater = priorMacroCraters[craterIndex];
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
            crater.impactAzimuthRadians = static_cast<float>(transportImpactAzimuthRadians(
                currentDirection, advected, static_cast<double>(crater.impactAzimuthRadians)));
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
        const double hostFluidMobility = hostCell < inputs.surfaceFluidMobilityFactors.size()
                                             ? std::clamp(inputs.surfaceFluidMobilityFactors[hostCell], 0.0, 1.0)
                                             : 0.0;
        if (!(hostSkinKelvin < hostSolidusKelvin) || hostFluidMobility >= 0.5) {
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

        if (computeResidualCraterReliefMeters(crater) > 0.0) {
            static_cast<void>(retainedMacroCraters.append(crater));
        }
    }
    return retainedMacroCraters;
}

std::vector<ImpactCraterRecord> extractExcessMacroCratersForBaking(
    history::PagedHistoryChannel<ImpactCraterRecord>& macroCratersInOut, std::uint32_t maximumRetentionCount,
    double characteristicCellSpacingMeters) {
    std::vector<ImpactCraterRecord> evictedCraters;
    if (macroCratersInOut.size() <= maximumRetentionCount) {
        return evictedCraters;
    }

    // Eviction priority puts craters that bake with lowest geometric residual into the tail first:
    // 1. Heavily buried/degraded craters (residual relief < 30 m)
    // 2. Grid-resolvable craters (D >= 0.75 * cellSpacing, largest first so Voronoi cells capture bowl + rim cleanly)
    // 3. Remaining sub-grid craters with lowest residual relief.
    const double gridResolvableDiameterMeters = std::max(0.75 * characteristicCellSpacingMeters, 1.0);
    const auto keepPriority = [&](const ImpactCraterRecord& record) noexcept -> double {
        const double residualReliefMeters = computeResidualCraterReliefMeters(record);
        if (residualReliefMeters < 30.0) {
            return residualReliefMeters;
        }
        const double diameterMeters = 2.0 * static_cast<double>(record.rimRadiusMeters);
        if (diameterMeters >= gridResolvableDiameterMeters) {
            return 100.0 + (1.0e9 / std::max(diameterMeters, 1.0));
        }
        return 1.0e6 + residualReliefMeters + 0.05 * diameterMeters;
    };

    std::vector<ImpactCraterRecord> orderedCraters;
    orderedCraters.reserve(macroCratersInOut.size());
    for (std::size_t index = 0U; index < macroCratersInOut.size(); ++index) {
        orderedCraters.push_back(macroCratersInOut[index]);
    }
    std::ranges::stable_sort(orderedCraters,
                             [&](const ImpactCraterRecord& left, const ImpactCraterRecord& right) noexcept {
                                 return keepPriority(left) > keepPriority(right);
                             });
    evictedCraters.assign(orderedCraters.begin() + static_cast<std::ptrdiff_t>(maximumRetentionCount),
                          orderedCraters.end());
    macroCratersInOut.clear();
    for (std::size_t index = 0U; index < maximumRetentionCount; ++index) {
        static_cast<void>(macroCratersInOut.append(orderedCraters[index]));
    }
    return evictedCraters;
}

} // namespace derivean::simulation::crustalImpacts
