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

// Detaches conserved silicate mass, enthalpy, carbonate, and top-down layered surficial cover:
//   1. Pedogenic soilRegolithMassKilograms (topmost layer),
//   2. Unconsolidated/lithified (coarse, fine) siliciclastics,
//   3. Crystalline basement (basalt, felsic) split via Paola et al. (1992).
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
    const double erodedFraction = std::clamp(erodedSilicateKilograms / geometry.silicateMassKilograms, 0.0, 1.0);
    load.erodedBasaltKilograms = geometry.basaltMassKilograms * erodedFraction;
    load.erodedFelsicKilograms = geometry.felsicMassKilograms * erodedFraction;
    const double actualErodedSilicate = load.erodedBasaltKilograms + load.erodedFelsicKilograms;
    const double specificEnthalpy =
        geometry.totalCrustMassKilograms > 0.0
            ? (columns.crustInternalEnergyJoules[cellIndex] / geometry.totalCrustMassKilograms)
            : 0.0;
    load.erodedEnergyJoules = actualErodedSilicate * specificEnthalpy;
    load.actualRockDepthMeters =
        actualErodedSilicate / (geometry.silicateDensityKilogramsPerCubicMeter * std::max(cellAreaSquareMeters, 1.0));

    const double donorSoil =
        (cellIndex < columns.soilRegolithMassKilograms.size() && columns.soilRegolithMassKilograms[cellIndex] > 0.0)
            ? std::min(columns.soilRegolithMassKilograms[cellIndex], geometry.silicateMassKilograms)
            : 0.0;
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
