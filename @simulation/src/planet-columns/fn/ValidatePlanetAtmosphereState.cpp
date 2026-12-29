#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "column-biosphere/fn/EvaluateChapmanOzoneColumn.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::planetColumns::detail {

std::expected<void, std::string> validatePlanetAtmosphereState(const PlanetColumns& columns) {
    const auto& atmosphere = columns.atmosphere;
    if (!std::isfinite(atmosphere.mantleWaterMassKilograms) || atmosphere.mantleWaterMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.mantleCarbonDioxideMassKilograms) ||
        atmosphere.mantleCarbonDioxideMassKilograms < 0.0 || !std::isfinite(atmosphere.mantleNitrogenMassKilograms) ||
        atmosphere.mantleNitrogenMassKilograms < 0.0 || !std::isfinite(atmosphere.mantleSaltMassKilograms) ||
        atmosphere.mantleSaltMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.crustCarbonateCarbonDioxideMassKilograms) ||
        atmosphere.crustCarbonateCarbonDioxideMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.condensedSurfaceWaterMassKilograms) ||
        atmosphere.condensedSurfaceWaterMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.dissolvedSurfaceSaltMassKilograms) ||
        atmosphere.dissolvedSurfaceSaltMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.dissolvedSurfaceCarbonateMassKilograms) ||
        atmosphere.dissolvedSurfaceCarbonateMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.dissolvedSurfaceSilicaMassKilograms) ||
        atmosphere.dissolvedSurfaceSilicaMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericWaterVaporMassKilograms) ||
        atmosphere.atmosphericWaterVaporMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericCarbonDioxideMassKilograms) ||
        atmosphere.atmosphericCarbonDioxideMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericNitrogenMassKilograms) ||
        atmosphere.atmosphericNitrogenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericOxygenMassKilograms) || atmosphere.atmosphericOxygenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericSilicateVaporMassKilograms) ||
        atmosphere.atmosphericSilicateVaporMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.buriedOrganicCarbonMassKilograms) ||
        atmosphere.buriedOrganicCarbonMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.crustalOxidizedOxygenMassKilograms) ||
        atmosphere.crustalOxidizedOxygenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.volatileAndAtmosphereInternalEnergyJoules) ||
        atmosphere.volatileAndAtmosphereInternalEnergyJoules < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedWaterMassKilograms) ||
        atmosphere.cumulativeEscapedWaterMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedCarbonDioxideMassKilograms) ||
        atmosphere.cumulativeEscapedCarbonDioxideMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedNitrogenMassKilograms) ||
        atmosphere.cumulativeEscapedNitrogenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedOxygenMassKilograms) ||
        atmosphere.cumulativeEscapedOxygenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedSilicateVaporMassKilograms) ||
        atmosphere.cumulativeEscapedSilicateVaporMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedAtmosphericEnergyJoules) ||
        atmosphere.cumulativeEscapedAtmosphericEnergyJoules < 0.0 ||
        !std::isfinite(atmosphere.cumulativeBolideDeliveredWaterMassKilograms) ||
        atmosphere.cumulativeBolideDeliveredWaterMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms) ||
        atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms) ||
        atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.surfacePressurePascals) || atmosphere.surfacePressurePascals < 0.0 ||
        !std::isfinite(atmosphere.waterVaporPartialPressurePascals) ||
        atmosphere.waterVaporPartialPressurePascals < 0.0 ||
        !std::isfinite(atmosphere.carbonDioxidePartialPressurePascals) ||
        atmosphere.carbonDioxidePartialPressurePascals < 0.0 ||
        !std::isfinite(atmosphere.nitrogenPartialPressurePascals) || atmosphere.nitrogenPartialPressurePascals < 0.0 ||
        !std::isfinite(atmosphere.oxygenPartialPressurePascals) || atmosphere.oxygenPartialPressurePascals < 0.0 ||
        !std::isfinite(atmosphere.silicateVaporPartialPressurePascals) ||
        atmosphere.silicateVaporPartialPressurePascals < 0.0 || !std::isfinite(atmosphere.ozoneColumnDobsonUnits) ||
        atmosphere.ozoneColumnDobsonUnits < 0.0 || !std::isfinite(atmosphere.meanMolarMassKilogramsPerMole) ||
        !(atmosphere.meanMolarMassKilogramsPerMole > 0.0) || !std::isfinite(atmosphere.scaleHeightMeters) ||
        !(atmosphere.scaleHeightMeters > 0.0) || !std::isfinite(atmosphere.infraredOpticalDepth) ||
        atmosphere.infraredOpticalDepth < 0.0 || !std::isfinite(atmosphere.greenhouseBlanketingFactor) ||
        !(atmosphere.greenhouseBlanketingFactor >= 1.0) || !std::isfinite(atmosphere.effectiveBondAlbedo) ||
        atmosphere.effectiveBondAlbedo < 0.0 || atmosphere.effectiveBondAlbedo > 1.0 ||
        !std::isfinite(atmosphere.steamSaturationFraction) || atmosphere.steamSaturationFraction < 0.0 ||
        atmosphere.steamSaturationFraction > 1.0 || !std::isfinite(atmosphere.silicateCondensateFraction) ||
        atmosphere.silicateCondensateFraction < 0.0 || atmosphere.silicateCondensateFraction > 1.0 ||
        !std::isfinite(atmosphere.minimumObservedMagmaOceanFraction) ||
        atmosphere.minimumObservedMagmaOceanFraction < 0.0 || atmosphere.minimumObservedMagmaOceanFraction > 1.0 ||
        !std::isfinite(atmosphere.lastEquilibratedMantleTemperatureKelvin) ||
        atmosphere.lastEquilibratedMantleTemperatureKelvin < 0.0) {
        return std::unexpected("PlanetColumns atmospheric & volatile state is invalid");
    }

    const double totalGasMassKilograms = atmosphere.totalAtmosphericGasMassKilograms();
    if (!columns.parameters.enableAtmosphere) {
        if (totalGasMassKilograms > 0.0 || atmosphere.surfacePressurePascals > 0.0 ||
            atmosphere.waterVaporPartialPressurePascals > 0.0 || atmosphere.carbonDioxidePartialPressurePascals > 0.0 ||
            atmosphere.nitrogenPartialPressurePascals > 0.0 || atmosphere.oxygenPartialPressurePascals > 0.0 ||
            atmosphere.silicateVaporPartialPressurePascals > 0.0 || atmosphere.ozoneColumnDobsonUnits > 0.0) {
            return std::unexpected("Airless PlanetColumns carries non-zero atmospheric gas or pressure");
        }
        return {};
    }

    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double planetRadius = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double surfaceArea = 4.0 * std::numbers::pi * planetRadius * planetRadius;
    const double expectedSurfacePressure = totalGasMassKilograms * (gravity / surfaceArea);
    const double pressureTolerance = 1.0e-8 * std::max(expectedSurfacePressure, 1.0) + 1.0e-6;
    if (std::abs(atmosphere.surfacePressurePascals - expectedSurfacePressure) > pressureTolerance) {
        return std::unexpected("PlanetColumns surfacePressurePascals disagrees with hydrostatic gas mass");
    }
    if (!(totalGasMassKilograms > 0.0)) {
        if (atmosphere.waterVaporPartialPressurePascals > 1.0e-6 ||
            atmosphere.carbonDioxidePartialPressurePascals > 1.0e-6 ||
            atmosphere.nitrogenPartialPressurePascals > 1.0e-6 || atmosphere.oxygenPartialPressurePascals > 1.0e-6 ||
            atmosphere.silicateVaporPartialPressurePascals > 1.0e-6 || atmosphere.ozoneColumnDobsonUnits > 1.0e-6) {
            return std::unexpected("Empty PlanetColumns atmosphere carries non-zero species partial pressure");
        }
        return {};
    }

    const double waterMoles =
        atmosphere.atmosphericWaterVaporMassKilograms / atmosphereState::waterMolarMassKilogramsPerMole;
    const double carbonDioxideMoles =
        atmosphere.atmosphericCarbonDioxideMassKilograms / atmosphereState::carbonDioxideMolarMassKilogramsPerMole;
    const double nitrogenMoles =
        atmosphere.atmosphericNitrogenMassKilograms / atmosphereState::nitrogenMolarMassKilogramsPerMole;
    const double oxygenMoles =
        atmosphere.atmosphericOxygenMassKilograms / atmosphereState::oxygenMolarMassKilogramsPerMole;
    const double silicateMoles =
        atmosphere.atmosphericSilicateVaporMassKilograms / atmosphereState::silicateVaporMolarMassKilogramsPerMole;
    const double totalMoles = waterMoles + carbonDioxideMoles + nitrogenMoles + oxygenMoles + silicateMoles;
    const double expectedMeanMolarMass = totalMoles > 0.0 ? std::clamp(totalGasMassKilograms / totalMoles, 0.002, 0.10)
                                                          : atmosphereState::earthReferenceAirMolarMassKilogramsPerMole;
    if (std::abs(atmosphere.meanMolarMassKilogramsPerMole - expectedMeanMolarMass) >
        1.0e-8 * expectedMeanMolarMass + 1.0e-12) {
        return std::unexpected("PlanetColumns meanMolarMassKilogramsPerMole disagrees with gas mole fractions");
    }
    const double expectedWaterPressure = totalMoles > 0.0 ? ((waterMoles / totalMoles) * expectedSurfacePressure) : 0.0;
    const double expectedCarbonDioxidePressure =
        totalMoles > 0.0 ? ((carbonDioxideMoles / totalMoles) * expectedSurfacePressure) : 0.0;
    const double expectedNitrogenPressure =
        totalMoles > 0.0 ? ((nitrogenMoles / totalMoles) * expectedSurfacePressure) : 0.0;
    const double expectedOxygenPressure =
        totalMoles > 0.0 ? ((oxygenMoles / totalMoles) * expectedSurfacePressure) : 0.0;
    const double expectedSilicatePressure =
        totalMoles > 0.0 ? ((silicateMoles / totalMoles) * expectedSurfacePressure) : 0.0;
    const double expectedOzoneColumn = columnBiosphere::evaluateChapmanOzoneColumnDobsonUnits(expectedOxygenPressure);
    if (std::abs(atmosphere.waterVaporPartialPressurePascals - expectedWaterPressure) > pressureTolerance ||
        std::abs(atmosphere.carbonDioxidePartialPressurePascals - expectedCarbonDioxidePressure) > pressureTolerance ||
        std::abs(atmosphere.nitrogenPartialPressurePascals - expectedNitrogenPressure) > pressureTolerance ||
        std::abs(atmosphere.oxygenPartialPressurePascals - expectedOxygenPressure) > pressureTolerance ||
        std::abs(atmosphere.silicateVaporPartialPressurePascals - expectedSilicatePressure) > pressureTolerance ||
        std::abs(atmosphere.ozoneColumnDobsonUnits - expectedOzoneColumn) >
            1.0e-6 * std::max(expectedOzoneColumn, 1.0) + 1.0e-6) {
        return std::unexpected("PlanetColumns species partial pressures disagree with Dalton mole fractions");
    }
    return {};
}

} // namespace derivean::simulation::planetColumns::detail
