#include "column-impacts/fn/SegregateImpactMetallicCore.hpp"

#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DepositMetallicIronToCore.hpp"

#include <algorithm>

namespace derivean::simulation::columnImpacts {

double computePromptSolidImpactIronCoreSegregationFraction(const crustalImpacts::BolideImpactSurfaceResponse& response,
                                                           double accretedIronMassKilograms) noexcept {
    if (!(accretedIronMassKilograms > 0.0) || response.airburstOccurred || !(response.finalRimDiameterMeters > 0.0)) {
        return 0.0;
    }
    const double accretedIronVolumeCubicMeters =
        accretedIronMassKilograms / planetColumns::referenceIronDensityKilogramsPerCubicMeter;
    const double meltToIronVolumeRatio =
        response.impactMeltVolumeCubicMeters / std::max(accretedIronVolumeCubicMeters, 1.0e-12);
    const double meltPondMobilizationFactor =
        math::evaluateSmoothStep(minimumImpactMeltToIronVolumeRatioForDiapirSegregation,
                                 fullImpactMeltToIronVolumeRatioForDiapirSegregation, meltToIronVolumeRatio);
    const double lithosphereBreachFactor =
        math::evaluateSmoothStep(impactDiapirLithosphericPenetrationOnsetRatio,
                                 impactDiapirLithosphericPenetrationFullRatio, response.lithosphericPenetrationRatio);
    const double targetThermalWeakeningFactor = 1.0 - std::clamp(response.solidCrustCompetenceFactor, 0.0, 1.0);
    const double rawSegregationFraction =
        maximumSolidImpactPromptCoreIronSegregationFraction * meltPondMobilizationFactor *
            std::max(lithosphereBreachFactor, targetThermalWeakeningFactor) +
        (1.0 - maximumSolidImpactPromptCoreIronSegregationFraction) * targetThermalWeakeningFactor;
    return std::clamp(rawSegregationFraction, 0.0, 1.0);
}

PromptImpactIronCorePartition partitionPromptSolidImpactRefractoryAccretion(
    const crustalImpacts::BolideImpactSurfaceResponse& response, const BolideAccretionPartition& accretion) noexcept {
    const double segregationFraction =
        computePromptSolidImpactIronCoreSegregationFraction(response, accretion.accretedIronMassKilograms);
    const double coreIronMassKilograms =
        std::clamp(accretion.accretedIronMassKilograms * segregationFraction, 0.0, accretion.accretedIronMassKilograms);
    const double totalIronEnthalpyJoules =
        accretion.solidIncomingEnthalpyJoules * accretion.solidProjectileMaterial.ironMassFraction;
    const double coreIronEnthalpyJoules =
        std::clamp(totalIronEnthalpyJoules * segregationFraction, 0.0, accretion.solidIncomingEnthalpyJoules);
    const double retainedIronMassKilograms = std::max(0.0, accretion.accretedIronMassKilograms - coreIronMassKilograms);
    const double retainedSilicateMassKilograms = std::max(0.0, accretion.accretedSilicateMassKilograms);
    const double retainedSolidMassKilograms = retainedIronMassKilograms + retainedSilicateMassKilograms;
    const double retainedEnthalpyJoules = std::max(0.0, accretion.solidIncomingEnthalpyJoules - coreIronEnthalpyJoules);
    return PromptImpactIronCorePartition{
        .coreSegregationFraction = segregationFraction,
        .coreSegregatedIronMassKilograms = coreIronMassKilograms,
        .coreSegregatedEnthalpyJoules = coreIronEnthalpyJoules,
        .crustRetainedMassKilograms = retainedSolidMassKilograms,
        .crustRetainedEnthalpyJoules = retainedEnthalpyJoules,
        .crustRetainedProjectileMaterial =
            ProjectileMaterialComposition{
                .ironMassFraction = retainedSolidMassKilograms > 0.0
                                        ? std::clamp(retainedIronMassKilograms / retainedSolidMassKilograms, 0.0, 1.0)
                                        : 0.0,
                .silicateMassFraction =
                    retainedSolidMassKilograms > 0.0
                        ? std::clamp(retainedSilicateMassKilograms / retainedSolidMassKilograms, 0.0, 1.0)
                        : 1.0,
                .specificHeatCapacityJoulesPerKilogramKelvin =
                    accretion.solidProjectileMaterial.specificHeatCapacityJoulesPerKilogramKelvin,
            },
    };
}

void commitPromptImpactIronCoreSegregation(planetColumns::PlanetColumns& columns,
                                           const PromptImpactIronCorePartition& partition,
                                           ColumnImpactStepSummary& summaryInOut) noexcept {
    if (!(partition.coreSegregatedIronMassKilograms > 0.0) && !(partition.coreSegregatedEnthalpyJoules > 0.0)) {
        return;
    }
    planetColumns::depositMetallicIronIntoCoreReservoir(columns, partition.coreSegregatedIronMassKilograms,
                                                        partition.coreSegregatedEnthalpyJoules, false);
    summaryInOut.accretedCoreMassKilograms += partition.coreSegregatedIronMassKilograms;
}

} // namespace derivean::simulation::columnImpacts
