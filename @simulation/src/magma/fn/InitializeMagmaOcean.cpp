#include "magma/fn/InitializeMagmaOcean.hpp"

#include "magma/constant/InitialSilicate.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::magma {
namespace {

// Uniform orientation in solid angle. The seed only rotates the initial field.
math::Vector3Double dipoleDirection(std::uint64_t seed) noexcept {
    const double vertical = math::sampleDeterministicSignedUnit(seed, 0);
    const double longitude = std::numbers::pi * math::sampleDeterministicSignedUnit(seed, 1);
    const double horizontal = std::sqrt(1.0 - vertical * vertical);
    return {horizontal * std::cos(longitude), vertical, horizontal * std::sin(longitude)};
}

} // namespace

std::shared_ptr<const MagmaOcean> initializeMagmaOcean(const sphere::VoronoiSphereGrid& grid, std::uint64_t seed) {
    // At every depth the coldest scenario adiabat must clear the liquidus.
    // 3337 K bounds the maximum of the pressure-dependent fit. See
    // docs/architecture.md, Initial magma ocean. Outside this regime a
    // reference-pressure melt fraction cannot stand for the full column.
    static_assert(initialMeanPotentialTemperatureKelvin - initialDipoleAmplitudeKelvin >= 3337.0);
    constexpr double meanEnthalpyJoulesPerKilogram =
        specificHeatJoulesPerKilogramKelvin * (initialMeanPotentialTemperatureKelvin - referenceSolidusKelvin) +
        latentHeatJoulesPerKilogram;
    constexpr double amplitudeJoulesPerKilogram = initialDipoleAmplitudeKelvin * specificHeatJoulesPerKilogramKelvin;
    const auto count = grid.totalCellCount;
    const double area = grid.totalSurfaceAreaSquareMeters;
    const double radiusSquared = grid.planetRadiusMeters * grid.planetRadiusMeters;
    if (count == 0 || grid.cellAreasSquareMeters.size() != count || grid.cellNormalIntegrals.size() != count ||
        !(area > 0.0) || !std::isfinite(area) || !(grid.planetRadiusMeters > 0.0) || !std::isfinite(radiusSquared)) {
        return {};
    }
    const auto axis = dipoleDirection(seed);
    auto ocean = std::make_shared<MagmaOcean>();
    ocean->cells.reserve(count);
    double weightedTemperature = 0.0;
    for (std::size_t index = 0; index < count; ++index) {
        const double cellArea = grid.cellAreasSquareMeters[index];
        if (!std::isfinite(cellArea) || !(cellArea > 0.0)) {
            return {};
        }
        // Integrate the same continuous dipole over the true polygon on
        // either grid. The normal integral of the closed sphere is zero.
        const double projection =
            math::computeDotProduct(grid.cellNormalIntegrals[index], axis) * radiusSquared / cellArea;
        if (!(std::abs(projection) <= 1.0)) {
            return {};
        }
        const double mass = bulkSilicateMassKilograms * (cellArea / area);
        const double enthalpy = mass * (meanEnthalpyJoulesPerKilogram + amplitudeJoulesPerKilogram * projection);
        const auto cell = evaluateReferenceSilicate(mass, enthalpy);
        if (!cell) {
            return {};
        }
        ocean->cells.push_back(*cell);
        ocean->silicateMassKilograms += mass;
        ocean->enthalpyJoules += enthalpy;
        weightedTemperature += mass * cell->potentialTemperatureKelvin;
    }
    ocean->meanPotentialTemperatureKelvin = weightedTemperature / ocean->silicateMassKilograms;
    // Refuse inconsistent geometry or inventory. Never adjust a cell to
    // repair a failed conservation check.
    constexpr double relativeTolerance = 1.0e-11;
    constexpr double targetEnthalpy = bulkSilicateMassKilograms * meanEnthalpyJoulesPerKilogram;
    if (!(std::abs(ocean->silicateMassKilograms / bulkSilicateMassKilograms - 1.0) <= relativeTolerance) ||
        !(std::abs(ocean->enthalpyJoules / targetEnthalpy - 1.0) <= relativeTolerance) ||
        !std::isfinite(ocean->meanPotentialTemperatureKelvin)) {
        return {};
    }
    return ocean;
}

} // namespace derivean::simulation::magma
