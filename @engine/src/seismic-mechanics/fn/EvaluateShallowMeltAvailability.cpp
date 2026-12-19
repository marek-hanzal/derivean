#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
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
    const double areaSquareMeters =
        std::clamp(columns->grid->cellAreasSquareMeters[columnIndex], 1.0, maximumFissureMeltCatchmentAreaSquareMeters);
    const double liquidFraction = std::clamp(columns->surfaceLiquidFraction[columnIndex], 0.0, 1.0);
    const double crustTemperatureKelvin = columns->crustTemperatureKelvin[columnIndex];

    result.surfaceSkinTemperatureKelvin = columns->surfaceTemperatureKelvin[columnIndex];
    result.solidusTemperatureKelvin = basalt.solidus.referenceTemperatureKelvin;
    result.liquidusTemperatureKelvin = basalt.liquidus->referenceTemperatureKelvin;
    result.densityKilogramsPerCubicMeter = basalt.referenceDensityKilogramsPerCubicMeter;
    result.specificHeatJoulesPerKilogramKelvin = basalt.specificHeatCapacityJoulesPerKilogramKelvin;
    result.latentHeatOfFusionJoulesPerKilogram = basalt.latentHeatOfFusionJoulesPerKilogram;
    result.liquidViscosityPascalSeconds = basalt.liquidViscosityPascalSeconds;
    result.thermalEmissivity = basalt.surfaceThermalEmissivity;

    if (!(liquidFraction > 0.01) || !(crustTemperatureKelvin >= result.solidusTemperatureKelvin)) {
        return result;
    }

    const double crustThickness =
        columns->basaltThicknessMeters[columnIndex] + columns->felsicThicknessMeters[columnIndex];
    const double availableThicknessMeters = std::clamp(crustThickness * liquidFraction, 0.0, 2.0);
    if (!(availableThicknessMeters > 1.0e-6)) {
        return result;
    }

    const double transferableVolume = availableThicknessMeters * areaSquareMeters;
    const double transferableMass = transferableVolume * result.densityKilogramsPerCubicMeter;
    result.hasAuthoritativeShallowMelt = true;
    result.donorCatchmentAreaSquareMeters = areaSquareMeters;
    result.meltTemperatureKelvin = std::clamp(crustTemperatureKelvin, result.solidusTemperatureKelvin, 2400.0);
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
