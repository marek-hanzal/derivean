#include "crustal-impacts/fn/UpdateSurvivingMacroCraters.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts {
namespace {

[[nodiscard]] double computeResidualCraterReliefMeters(const ImpactCraterRecord& record) noexcept {
    const double retentionScale =
        std::max(1.0 - std::clamp(static_cast<double>(record.degradationFraction), 0.0, 1.0), 0.0);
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
        const double hostLiquidusKelvin =
            hostCell < inputs.structuralCrustLiquidusTemperatureKelvin.size()
                ? std::max(inputs.structuralCrustLiquidusTemperatureKelvin[hostCell], hostSolidusKelvin + 50.0)
                : (hostSolidusKelvin + 200.0);
        const double hostFluidMobility = hostCell < inputs.surfaceFluidMobilityFactors.size()
                                             ? std::clamp(inputs.surfaceFluidMobilityFactors[hostCell], 0.0, 1.0)
                                             : 0.0;
        const double hostCompetence =
            computeSolidCrustCompetenceFactor(hostSkinKelvin, hostSolidusKelvin, hostLiquidusKelvin, hostFluidMobility);
        if (!(hostCompetence > 0.0)) {
            continue;
        }

        // Cumulative dt-independent multiplicative survival semigroup:
        //   R(t + dt) = R(t) * (1 - f_sub) * (1 - f_sea) * exp(-dLambda_strain) * exp(-dt / tau_visc)
        // Guarantees 1 x 10 Myr == 10 x 1 Myr with zero hardcoded 0.05 / 0.15 per-step erasure cliffs (CEB-27).
        const double hostSubductedFraction =
            hostCell < inputs.stepSubductedCrustFraction.size()
                ? std::clamp(static_cast<double>(inputs.stepSubductedCrustFraction[hostCell]), 0.0, 1.0)
                : 0.0;
        const double hostSeafloorCreationFraction =
            hostCell < inputs.stepSeafloorCreationFraction.size()
                ? std::clamp(static_cast<double>(inputs.stepSeafloorCreationFraction[hostCell]), 0.0, 1.0)
                : 0.0;
        const double resurfacingSurvivalFraction = (1.0 - hostSubductedFraction) * (1.0 - hostSeafloorCreationFraction);
        if (!(resurfacingSurvivalFraction > 0.0)) {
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
        const double strainOpticalDepth = sizeResistance * (strainRate * inputs.stepDurationSeconds) *
                                          (1.0 + 1.5 * damage) / craterTectonicDegradationStrainScale;

        double retentionFactor = std::clamp(1.0 - static_cast<double>(crater.degradationFraction), 0.0, 1.0) *
                                 resurfacingSurvivalFraction * std::exp(-std::min(strainOpticalDepth, 60.0));

        // Thermal/viscous topographic relaxation (Solomon, Comer & Head 1982, JGR 87, 3975-3992; Melosh 1989 Ch. 10)
        // driven directly by authoritative ShearViscosity.cpp EOS rheology (Karato & Wu 1993 + Costa et al. 2009):
        // larger craters sample deeper, hotter crust along the conductive geotherm and relax smoothly across partial
        // melting while surviving intact on cold thick ancient cratons.
        const bool hasExplicitLithosphere = hostCell < inputs.lithosphereThicknessMeters.size();
        if ((hasExplicitLithosphere || hostCompetence < 1.0) && inputs.stepDurationSeconds > 0.0) {
            const double craterDiameterMeters = 2.0 * static_cast<double>(crater.rimRadiusMeters);
            const double flowDepthMeters = std::min(craterViscousRelaxationDepthToDiameterRatio * craterDiameterMeters,
                                                    craterViscousRelaxationMaximumFlowDepthMeters);
            const double depthFraction =
                hasExplicitLithosphere
                    ? std::clamp(flowDepthMeters / std::max(inputs.lithosphereThicknessMeters[hostCell], 1000.0), 0.0,
                                 1.0)
                    : 0.0;
            const double flowTemperatureKelvin =
                hostSkinKelvin + depthFraction * std::max(hostSolidusKelvin - hostSkinKelvin, 0.0);
            const double hostGravity =
                hostCell < inputs.surfaceGravityMetersPerSecondSquared.size()
                    ? std::clamp(inputs.surfaceGravityMetersPerSecondSquared[hostCell], 0.1, 100.0)
                    : earthReferenceSurfaceGravityMetersPerSecondSquared;
            const double hostDensity = hostCell < inputs.targetRockDensityKilogramsPerCubicMeter.size()
                                           ? std::max(inputs.targetRockDensityKilogramsPerCubicMeter[hostCell], 500.0)
                                           : 2950.0;
            const double flowPressurePascals = hostDensity * hostGravity * flowDepthMeters;
            const double effectiveViscosityPascalSeconds = computeCrustalRelaxationViscosityPascalSeconds(
                hostDensity, flowPressurePascals, flowTemperatureKelvin, hostSolidusKelvin, hostLiquidusKelvin,
                hostFluidMobility);
            const double relaxationTimescaleSeconds = (4.0 * std::numbers::pi * effectiveViscosityPascalSeconds) /
                                                      std::max(hostDensity * hostGravity * craterDiameterMeters, 1.0);
            if (relaxationTimescaleSeconds > 0.0 && std::isfinite(relaxationTimescaleSeconds)) {
                retentionFactor *= std::exp(-std::min(inputs.stepDurationSeconds / relaxationTimescaleSeconds, 60.0));
            }
        }

        const double updatedDegradation = std::clamp(1.0 - retentionFactor, 0.0, maximumCraterDegradationFraction);
        crater.degradationFraction = static_cast<float>(updatedDegradation);

        if (computeResidualCraterReliefMeters(crater) >= minimumSurvivingCraterReliefMeters) {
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
