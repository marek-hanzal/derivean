#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::seismicMechanics {

AuthoritativeMeltAvailabilitySample sampleAuthoritativeShallowMeltAvailability(
    const planetRun::Snapshot* snapshot, const surfaceExplorer::SurfaceRelief* /*relief*/,
    const glm::dvec3& unitDirection) noexcept {
    AuthoritativeMeltAvailabilitySample result{};
    const auto* columns = snapshot != nullptr ? snapshot->columns() : nullptr;
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        return result;
    }

    const double length = glm::length(unitDirection);
    const glm::dvec3 normalized =
        (std::isfinite(length) && length > 1.0e-9) ? (unitDirection / length) : glm::dvec3{0.0, 1.0, 0.0};
    const std::uint32_t columnIndex =
        world::voronoiSphere::locateVoronoiCell(*columns->grid, {normalized.x, normalized.y, normalized.z});
    result.donorCellIndex = columnIndex;
    result.hasValidDonorCellIndex = true;

    const auto& basalt = simulation::thermodynamics::basaltEquationOfState;
    const auto& felsic = simulation::thermodynamics::felsicEquationOfState;
    const auto& iron = simulation::thermodynamics::ironEquationOfState;
    const auto bulkCrust = simulation::planetColumns::computeColumnCrustBulkProperties(*columns, columnIndex);
    const auto crustPhase = simulation::planetColumns::computeCrustPhaseProperties(bulkCrust.felsicMassFraction,
                                                                                   bulkCrust.ironMassFraction);
    const double areaSquareMeters =
        std::clamp(columns->grid->cellAreasSquareMeters[columnIndex], 1.0, maximumFissureMeltCatchmentAreaSquareMeters);
    const double liquidFraction = bulkCrust.totalMassKilograms > 0.0
                                      ? surfaceExplorer::readColumnEffectiveSurfaceLiquidFraction(*columns, columnIndex)
                                      : 0.0;
    const double crustTemperatureKelvin = columns->crustTemperatureKelvin[columnIndex];
    const double felsicSilicateFraction = bulkCrust.felsicSilicateFraction;
    const double ironMassFraction = std::clamp(bulkCrust.ironMassFraction, 0.0, 1.0);

    result.surfaceSkinTemperatureKelvin = columns->surfaceTemperatureKelvin[columnIndex];
    result.solidusTemperatureKelvin = crustPhase.solidusTemperatureKelvin;
    result.liquidusTemperatureKelvin = crustPhase.liquidusTemperatureKelvin;
    result.densityKilogramsPerCubicMeter = bulkCrust.bulkDensityKilogramsPerCubicMeter;
    result.specificHeatJoulesPerKilogramKelvin = crustPhase.specificHeatJoulesPerKilogramKelvin;
    result.latentHeatOfFusionJoulesPerKilogram = crustPhase.latentHeatJoulesPerKilogram;
    const double silicateLogViscosity =
        (1.0 - felsicSilicateFraction) * std::log(std::max(basalt.liquidViscosityPascalSeconds, 1.0e-3)) +
        felsicSilicateFraction * std::log(std::max(felsic.liquidViscosityPascalSeconds, 1.0e-3));
    result.liquidViscosityPascalSeconds =
        std::exp((1.0 - ironMassFraction) * silicateLogViscosity +
                 ironMassFraction * std::log(std::max(iron.liquidViscosityPascalSeconds, 1.0e-3)));
    const double silicateThermalEmissivity = (1.0 - felsicSilicateFraction) * basalt.surfaceThermalEmissivity +
                                             felsicSilicateFraction * felsic.surfaceThermalEmissivity;
    result.thermalEmissivity =
        (1.0 - ironMassFraction) * silicateThermalEmissivity + ironMassFraction * iron.surfaceThermalEmissivity;

    if (!std::isfinite(crustTemperatureKelvin) || !(liquidFraction > 0.01) ||
        !(crustTemperatureKelvin >= result.solidusTemperatureKelvin)) {
        return result;
    }

    const double availableThicknessMeters = bulkCrust.totalMassKilograms > 0.0
                                                ? std::clamp(bulkCrust.totalThicknessMeters * liquidFraction, 0.0, 2.0)
                                                : 0.0;
    if (!(availableThicknessMeters > 1.0e-6)) {
        return result;
    }

    const double transferableVolume = availableThicknessMeters * areaSquareMeters;
    const double transferableMass = transferableVolume * result.densityKilogramsPerCubicMeter;
    result.hasAuthoritativeShallowMelt = true;
    result.donorCatchmentAreaSquareMeters = areaSquareMeters;
    result.meltTemperatureKelvin = std::max(crustTemperatureKelvin, result.solidusTemperatureKelvin);
    result.availableMeltThicknessMeters = availableThicknessMeters;
    result.initialTransferableMeltVolumeCubicMeters = transferableVolume;
    result.initialTransferableMeltMassKilograms = transferableMass;
    result.liquidMassFraction = liquidFraction;
    result.initialTransferableMeltEnthalpyJoules =
        transferableMass * (result.specificHeatJoulesPerKilogramKelvin * result.meltTemperatureKelvin +
                            result.latentHeatOfFusionJoulesPerKilogram * result.liquidMassFraction);
    return result;
}

} // namespace derivean::engine::seismicMechanics
