#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::planetColumns::detail {

std::expected<double, std::string> verifyConstituentMassStep(const PlanetColumnBalance& beforeBalance,
                                                             const PlanetColumnBalance& afterBalance,
                                                             const BolideStepConservationDeltas& bolideDeltas) {
    const double escapedWaterDelta =
        afterBalance.cumulativeEscapedWaterMassKilograms - beforeBalance.cumulativeEscapedWaterMassKilograms;
    const double escapedCarbonDioxideDelta = afterBalance.cumulativeEscapedCarbonDioxideMassKilograms -
                                             beforeBalance.cumulativeEscapedCarbonDioxideMassKilograms;
    const double escapedNitrogenDelta =
        afterBalance.cumulativeEscapedNitrogenMassKilograms - beforeBalance.cumulativeEscapedNitrogenMassKilograms;
    const double escapedOxygenDelta =
        afterBalance.cumulativeEscapedOxygenMassKilograms - beforeBalance.cumulativeEscapedOxygenMassKilograms;
    const double escapedSilicateVaporDelta = afterBalance.cumulativeEscapedSilicateVaporMassKilograms -
                                             beforeBalance.cumulativeEscapedSilicateVaporMassKilograms;
    const double bolideWaterDelta = afterBalance.cumulativeBolideDeliveredWaterMassKilograms -
                                    beforeBalance.cumulativeBolideDeliveredWaterMassKilograms;
    const double bolideCarbonDioxideDelta = afterBalance.cumulativeBolideDeliveredCarbonDioxideMassKilograms -
                                            beforeBalance.cumulativeBolideDeliveredCarbonDioxideMassKilograms;
    const double bolideNitrogenDelta = afterBalance.cumulativeBolideDeliveredNitrogenMassKilograms -
                                       beforeBalance.cumulativeBolideDeliveredNitrogenMassKilograms;
    if (escapedWaterDelta < -1.0 || escapedCarbonDioxideDelta < -1.0 || escapedNitrogenDelta < -1.0 ||
        escapedOxygenDelta < -1.0 || escapedSilicateVaporDelta < -1.0 || bolideWaterDelta < -1.0 ||
        bolideCarbonDioxideDelta < -1.0 || bolideNitrogenDelta < -1.0) {
        return std::unexpected("Cumulative atmospheric escape or volatile delivery ledger decreased across a step");
    }

    const double cumulativeBolideVolatileSpeciesSum = afterBalance.cumulativeBolideDeliveredWaterMassKilograms +
                                                      afterBalance.cumulativeBolideDeliveredCarbonDioxideMassKilograms +
                                                      afterBalance.cumulativeBolideDeliveredNitrogenMassKilograms;
    const double cumulativeBolideVolatileAccreted = afterBalance.bolideLedger.totalVolatileAccretedMassKilograms();
    const double cumulativeBolideVolatileScale =
        std::max({cumulativeBolideVolatileAccreted, cumulativeBolideVolatileSpeciesSum, 1.0});
    const double stepBolideVolatileSpeciesSum = bolideWaterDelta + bolideCarbonDioxideDelta + bolideNitrogenDelta;
    const double stepBolideVolatileTolerance =
        massConservationRelativeTolerance *
            std::max({bolideDeltas.volatileAccretedMassKilograms, stepBolideVolatileSpeciesSum, 1.0}) +
        1.0e-13 * cumulativeBolideVolatileScale;
    if (std::abs(cumulativeBolideVolatileSpeciesSum - cumulativeBolideVolatileAccreted) >
            massConservationRelativeTolerance * cumulativeBolideVolatileScale ||
        std::abs(stepBolideVolatileSpeciesSum - bolideDeltas.volatileAccretedMassKilograms) >
            stepBolideVolatileTolerance) {
        return std::unexpected("Bolide volatile accretion ledger does not match per-species volatile delivery sum");
    }

    const double segregatedCoreIronDelta =
        computeCompensatedScalarDelta(beforeBalance.cumulativeSegregatedCoreIronMassKilograms,
                                      beforeBalance.cumulativeSegregatedCoreIronMassCompensationKilograms,
                                      afterBalance.cumulativeSegregatedCoreIronMassKilograms,
                                      afterBalance.cumulativeSegregatedCoreIronMassCompensationKilograms);
    if (segregatedCoreIronDelta < -1.0) {
        return std::unexpected("Cumulative crustal-to-core metallic iron segregation ledger decreased across a step");
    }

    const double beforeIron = beforeBalance.coreMassKilograms + beforeBalance.surfaceIronMassKilograms;
    const double afterIron = afterBalance.coreMassKilograms + afterBalance.surfaceIronMassKilograms;
    const double coreDrift = std::abs((afterBalance.coreMassKilograms - beforeBalance.coreMassKilograms) -
                                      (bolideDeltas.coreAccretedMassKilograms + segregatedCoreIronDelta));
    const double ironDrift = std::abs((afterIron - beforeIron) - bolideDeltas.ironAccretedMassKilograms);
    const double beforeSilicate =
        beforeBalance.mantleMassKilograms + beforeBalance.basaltMassKilograms + beforeBalance.felsicMassKilograms +
        beforeBalance.atmosphericSilicateVaporMassKilograms + beforeBalance.boundCarbonateCationMassKilograms +
        beforeBalance.dissolvedSurfaceSilicaMassKilograms + beforeBalance.crustalPoreSilicaAndIronSoluteMassKilograms;
    const double afterSilicate =
        afterBalance.mantleMassKilograms + afterBalance.basaltMassKilograms + afterBalance.felsicMassKilograms +
        afterBalance.atmosphericSilicateVaporMassKilograms + afterBalance.boundCarbonateCationMassKilograms +
        afterBalance.dissolvedSurfaceSilicaMassKilograms + afterBalance.crustalPoreSilicaAndIronSoluteMassKilograms;
    const double silicateDrift = std::abs((afterSilicate - beforeSilicate) + escapedSilicateVaporDelta -
                                          bolideDeltas.silicateAccretedMassKilograms);
    const double waterDrift =
        std::abs((afterBalance.totalConservedWaterMassKilograms - beforeBalance.totalConservedWaterMassKilograms) +
                 escapedWaterDelta - bolideWaterDelta);
    const double elementalCarbonDrift = std::abs((afterBalance.totalConservedElementalCarbonMassKilograms -
                                                  beforeBalance.totalConservedElementalCarbonMassKilograms) +
                                                 atmosphereState::carbonMassFractionOfCarbonDioxide *
                                                     (escapedCarbonDioxideDelta - bolideCarbonDioxideDelta));
    const double redoxOxygenDrift = std::abs(
        (afterBalance.totalConservedRedoxOxygenMassKilograms - beforeBalance.totalConservedRedoxOxygenMassKilograms) +
        escapedOxygenDelta +
        atmosphereState::oxygenMassFractionOfCarbonDioxide * (escapedCarbonDioxideDelta - bolideCarbonDioxideDelta));
    const double nitrogenDrift = std::abs(
        (afterBalance.totalConservedNitrogenMassKilograms - beforeBalance.totalConservedNitrogenMassKilograms) +
        escapedNitrogenDelta - bolideNitrogenDelta);
    const double evaporiteSaltDrift = std::abs(afterBalance.totalConservedEvaporiteSaltMassKilograms -
                                               beforeBalance.totalConservedEvaporiteSaltMassKilograms);
    const double spatialCarbonateDrift =
        std::abs(afterBalance.spatialCrustCarbonateMassKilograms - afterBalance.crustCarbonateMassKilograms);
    const double spatialCarbonateScale =
        std::max({afterBalance.crustCarbonateMassKilograms, afterBalance.spatialCrustCarbonateMassKilograms, 1.0});
    const double totalAtmosphericEscapedMassDelta = escapedWaterDelta + escapedCarbonDioxideDelta +
                                                    escapedNitrogenDelta + escapedOxygenDelta +
                                                    escapedSilicateVaporDelta;
    const double massDriftKilograms = std::abs(
        (afterBalance.totalMassKilograms - beforeBalance.totalMassKilograms) + totalAtmosphericEscapedMassDelta -
        (bolideDeltas.ironAccretedMassKilograms + bolideDeltas.silicateAccretedMassKilograms +
         bolideDeltas.volatileAccretedMassKilograms));
    const double massScaleKilograms = std::max(beforeBalance.totalMassKilograms, 1.0);
    const double elementalCarbonScale =
        std::max({beforeBalance.totalConservedElementalCarbonMassKilograms,
                  atmosphereState::carbonMassFractionOfCarbonDioxide * bolideCarbonDioxideDelta, 1.0});
    const double redoxOxygenScale =
        std::max({beforeBalance.totalConservedRedoxOxygenMassKilograms,
                  atmosphereState::oxygenMassFractionOfCarbonDioxide * bolideCarbonDioxideDelta, 1.0});
    if (coreDrift > massConservationRelativeTolerance * std::max(beforeBalance.coreMassKilograms, 1.0) ||
        ironDrift > massConservationRelativeTolerance * std::max(beforeIron, 1.0) ||
        silicateDrift > massConservationRelativeTolerance * std::max(beforeSilicate, 1.0) ||
        waterDrift > massConservationRelativeTolerance *
                         std::max({beforeBalance.totalConservedWaterMassKilograms, bolideWaterDelta, 1.0}) ||
        elementalCarbonDrift > massConservationRelativeTolerance * elementalCarbonScale ||
        redoxOxygenDrift > massConservationRelativeTolerance * redoxOxygenScale ||
        nitrogenDrift > massConservationRelativeTolerance *
                            std::max({beforeBalance.totalConservedNitrogenMassKilograms, bolideNitrogenDelta, 1.0}) ||
        evaporiteSaltDrift >
            massConservationRelativeTolerance * std::max(beforeBalance.totalConservedEvaporiteSaltMassKilograms, 1.0) ||
        spatialCarbonateDrift > massConservationRelativeTolerance * spatialCarbonateScale ||
        massDriftKilograms > massConservationRelativeTolerance * massScaleKilograms) {
        return std::unexpected(std::format("Constituent mass conservation violated: core={:.3e} iron={:.3e} "
                                           "silicate={:.3e} water={:.3e} carbon={:.3e} oxygen={:.3e} n2={:.3e} "
                                           "salt={:.3e} spatialCarbonate={:.3e} total={:.3e} kg",
                                           coreDrift, ironDrift, silicateDrift, waterDrift, elementalCarbonDrift,
                                           redoxOxygenDrift, nitrogenDrift, evaporiteSaltDrift, spatialCarbonateDrift,
                                           massDriftKilograms));
    }
    return totalAtmosphericEscapedMassDelta;
}

} // namespace derivean::simulation::planetColumns::detail
