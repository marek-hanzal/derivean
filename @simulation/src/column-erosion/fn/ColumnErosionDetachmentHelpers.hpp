#pragma once

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "column-erosion/fn/EvaluateColumnLithologyErodibility.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnErosion::detail {

struct ColumnDetachedErosionLoad {
    double erodedBasaltKilograms = 0.0;
    double erodedFelsicKilograms = 0.0;
    double erodedEnergyJoules = 0.0;
    double erodedCarbonateKilograms = 0.0;
    double donorRemovedSoilKilograms = 0.0;
    double transportedSoilKilograms = 0.0;
    double actualRockDepthMeters = 0.0;
    planetColumns::SiliciclasticDetachmentSplit detachment{};
};

struct StratifiedSilicateCompositionSplit {
    double erodedBasaltKilograms = 0.0;
    double erodedFelsicKilograms = 0.0;
};

// Splits detached silicate mass top-down across surficial sediment cover and stratified crystalline basement so
// surficial felsic sediment sitting over dense oceanic/lower-crustal basalt preserves its felsic provenance instead of
// transmuting into basalt via the whole-column bulk ratio. Strictly satisfies erodedBasalt <= availableBasalt,
// erodedFelsic <= availableFelsic, and erodedBasalt + erodedFelsic == min(detachedSilicateMassKilograms,
// totalSilicate).
[[nodiscard]] inline StratifiedSilicateCompositionSplit computeStratifiedSilicateCompositionSplit(
    double availableBasaltKilograms, double availableFelsicKilograms, double surficialCoverMassKilograms,
    double detachedSilicateMassKilograms) noexcept {
    StratifiedSilicateCompositionSplit split{};
    const double clampedBasalt = std::max(0.0, availableBasaltKilograms);
    const double clampedFelsic = std::max(0.0, availableFelsicKilograms);
    const double availableSilicate = clampedBasalt + clampedFelsic;
    const double clampedDetached = std::clamp(detachedSilicateMassKilograms, 0.0, availableSilicate);
    if (!(clampedDetached > 0.0)) {
        return split;
    }

    const double clampedCover = std::clamp(surficialCoverMassKilograms, 0.0, availableSilicate);
    const double detachedFromCover = std::min(clampedDetached, clampedCover);
    const double detachedFromBasement = std::max(0.0, clampedDetached - detachedFromCover);

    double coverFelsic = 0.0;
    double coverBasalt = 0.0;
    if (detachedFromCover > 0.0 && clampedCover > 0.0) {
        // Buoyant felsic sediment/crust (2700 kg/m^3) resides stratigraphically above denser mafic basalt (2950
        // kg/m^3), so felsic cover provenance is bounded by min(clampedCover, clampedFelsic) before drawing basaltic
        // cover.
        const double coverFelsicCapacity = std::min(clampedCover, clampedFelsic);
        const double coverFelsicFraction = std::clamp(coverFelsicCapacity / clampedCover, 0.0, 1.0);
        coverFelsic = std::min(clampedFelsic, detachedFromCover * coverFelsicFraction);
        coverBasalt = std::min(clampedBasalt, std::max(0.0, detachedFromCover - coverFelsic));
    }

    double basementFelsic = 0.0;
    double basementBasalt = 0.0;
    if (detachedFromBasement > 0.0) {
        const double remainingFelsic = std::max(0.0, clampedFelsic - coverFelsic);
        const double remainingBasalt = std::max(0.0, clampedBasalt - coverBasalt);
        basementFelsic = std::min(detachedFromBasement, remainingFelsic);
        basementBasalt = std::min(remainingBasalt, std::max(0.0, detachedFromBasement - basementFelsic));
    }

    split.erodedFelsicKilograms = coverFelsic + basementFelsic;
    split.erodedBasaltKilograms = coverBasalt + basementBasalt;
    return split;
}

// Exact closed-form inverse of top-down stratified Airy elevation drop (upper felsic before lower basalt, matching
// computeStratifiedSilicateCompositionSplit), returning the maximum eroded silicate mass [kg] whose Airy unloading
// lowers the donor column by at most dropAllowanceMeters.
[[nodiscard]] inline double computeStratifiedAiryElevationBoundMassKilograms(double availableBasaltKilograms,
                                                                             double availableFelsicKilograms,
                                                                             double cellAreaSquareMeters,
                                                                             double dropAllowanceMeters) noexcept {
    if (!(dropAllowanceMeters > 0.0) || !(cellAreaSquareMeters > 0.0)) {
        return 0.0;
    }
    const double clampedFelsic = std::max(0.0, availableFelsicKilograms);
    const double clampedBasalt = std::max(0.0, availableBasaltKilograms);
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const double felsicDropPerKilogram = ((1.0 / felsicDensity) - (1.0 / mantleDensity)) / cellAreaSquareMeters;
    const double basaltDropPerKilogram = ((1.0 / basaltDensity) - (1.0 / mantleDensity)) / cellAreaSquareMeters;
    const double felsicMass =
        felsicDropPerKilogram > 0.0 ? std::min(clampedFelsic, dropAllowanceMeters / felsicDropPerKilogram) : 0.0;
    const double remainingDrop = std::max(0.0, dropAllowanceMeters - felsicMass * felsicDropPerKilogram);
    const double basaltMass =
        basaltDropPerKilogram > 0.0 ? std::min(clampedBasalt, remainingDrop / basaltDropPerKilogram) : 0.0;
    return felsicMass + basaltMass;
}

// Detaches conserved silicate mass, enthalpy, carbonate, and top-down layered surficial cover:
//   1. Pedogenic soilRegolithMassKilograms (topmost layer),
//   2. Unconsolidated/lithified (coarse, fine) siliciclastics,
//   3. Crystalline basement (stratified upper felsic over lower basalt) split via Paola et al. (1992).
// When preserveTransportedSoil is true (fluvial), stripped soil enters the transported soil load for alluvial
// deposition on dry land or conversion to marine fine mud; otherwise (glacial), stripped soil converts to fine flour.
[[nodiscard]] inline ColumnDetachedErosionLoad detachConservedSilicateAndLithology(
    const planetColumns::PlanetColumns& columns, std::uint32_t cellIndex, double cellAreaSquareMeters,
    const ColumnSilicateErosionGeometry& geometry, double erodedSilicateKilograms, double sortingEnergyFactor,
    double coarseComminutionFraction, double maximumCarbonateStripFraction,
    bool preserveTransportedSoil = false) noexcept {
    ColumnDetachedErosionLoad load{};
    if (!(erodedSilicateKilograms > 0.0) || !(geometry.silicateMassKilograms > 0.0)) {
        return load;
    }
    const double donorSoil =
        (cellIndex < columns.soilRegolithMassKilograms.size() && columns.soilRegolithMassKilograms[cellIndex] > 0.0)
            ? std::min(columns.soilRegolithMassKilograms[cellIndex], geometry.silicateMassKilograms)
            : 0.0;
    const double donorClasticCover = std::min(std::max(0.0, columns.coarseSiliciclasticMassKilograms[cellIndex]) +
                                                  std::max(0.0, columns.fineSiliciclasticMassKilograms[cellIndex]),
                                              std::max(0.0, geometry.silicateMassKilograms - donorSoil));
    const double totalSurficialCover = donorSoil + donorClasticCover;
    const StratifiedSilicateCompositionSplit compositionSplit = computeStratifiedSilicateCompositionSplit(
        geometry.basaltMassKilograms, geometry.felsicMassKilograms, totalSurficialCover, erodedSilicateKilograms);
    load.erodedBasaltKilograms = compositionSplit.erodedBasaltKilograms;
    load.erodedFelsicKilograms = compositionSplit.erodedFelsicKilograms;
    const double actualErodedSilicate = load.erodedBasaltKilograms + load.erodedFelsicKilograms;
    const double specificEnthalpy =
        geometry.totalCrustMassKilograms > 0.0
            ? (columns.crustInternalEnergyJoules[cellIndex] / geometry.totalCrustMassKilograms)
            : 0.0;
    load.erodedEnergyJoules = actualErodedSilicate * specificEnthalpy;
    const double actualErodedVolumeCubicMeters =
        load.erodedBasaltKilograms / planetColumns::referenceBasaltDensityKilogramsPerCubicMeter +
        load.erodedFelsicKilograms / planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    load.actualRockDepthMeters = actualErodedVolumeCubicMeters / std::max(cellAreaSquareMeters, 1.0);

    if (donorSoil > 0.0) {
        load.donorRemovedSoilKilograms = std::min(actualErodedSilicate, donorSoil);
        const double remainingSilicate = std::max(0.0, actualErodedSilicate - load.donorRemovedSoilKilograms);
        load.detachment = planetColumns::evaluateTopDownSiliciclasticDetachment(
            geometry.basaltMassKilograms, geometry.felsicMassKilograms,
            columns.coarseSiliciclasticMassKilograms[cellIndex], columns.fineSiliciclasticMassKilograms[cellIndex],
            remainingSilicate, sortingEnergyFactor, coarseComminutionFraction);
        if (preserveTransportedSoil) {
            load.transportedSoilKilograms = load.donorRemovedSoilKilograms;
        } else {
            load.detachment.transportedFineKilograms += load.donorRemovedSoilKilograms;
        }
    } else {
        load.detachment = planetColumns::evaluateTopDownSiliciclasticDetachment(
            geometry.basaltMassKilograms, geometry.felsicMassKilograms,
            columns.coarseSiliciclasticMassKilograms[cellIndex], columns.fineSiliciclasticMassKilograms[cellIndex],
            actualErodedSilicate, sortingEnergyFactor, coarseComminutionFraction);
    }

    const double donorCarbonate = columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex];
    if (donorCarbonate > 0.0) {
        const double coverThickness =
            computeColumnSurficialCoverThicknessMeters(columns, cellIndex, cellAreaSquareMeters);
        const double carbonateStripFraction = std::clamp(
            load.actualRockDepthMeters / std::max(coverThickness, minimumErodibleSilicateCrustThicknessMeters), 0.0,
            maximumCarbonateStripFraction);
        load.erodedCarbonateKilograms = std::min(donorCarbonate, donorCarbonate * carbonateStripFraction);
    }
    return load;
}

} // namespace derivean::simulation::columnErosion::detail
