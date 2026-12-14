#include "initial-reference/Profile.hpp"
#include "initial-reference/Point.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <algorithm>
#include <numeric>
#include <utility>

namespace derivean::simulation::test::initialReference {
namespace {
// Keep the outward restart on the low-pressure side. The triple point itself has no unique two-endpoint split.
double boundary(double lower, double upper, const auto& deeper) {
    if (deeper(lower) || !deeper(upper)) {
        throw std::runtime_error(std::format("No phase bracket from {} to {} Pa", lower, upper));
    }
    while (upper - lower > .25) {
        const double trial = std::midpoint(lower, upper);
        if (deeper(trial)) {
            upper = trial;
        } else {
            lower = trial;
        }
    }
    return lower - .25;
}
} // namespace

Path pressurePath(initialPlanet::Parameters parameters) {
    const auto isentrope = referenceIsentrope(parameters);
    const auto periclase = boundary(10.e9, 25.e9, [&](double pressure) {
        return occupiedPoint(isentrope, pressure).silicate.liquidMassFraction < 1;
    });
    const auto coexistence = boundary(130.e9, 160.e9, [&](double pressure) {
        return occupiedPoint(isentrope, pressure).silicateCoexistence;
    });
    // The solid transition disappears from the stable envelope as it meets the solidus.
    const auto mineral = boundary(140.e9, 141.e9, [](double pressure) {
        auto range = thermodynamics::forsteriteLaw().temperatureRange(
            pressure, thermodynamics::EvaluationPurpose::occupiedVolume);
        if (!range) {
            throw std::runtime_error(range.error().reason);
        }
        return range->transitionTemperaturesKelvin.size() == 2;
    });
    Path path{isentrope, {coexistence, mineral, 136.e9, periclase, 0.}};
    std::ranges::sort(path.breaksPascals, std::greater{});
    return path;
}

Profile fromCenter(const Path& path, double centralPressurePascals, unsigned resolution) {
    return integrate(centralPressurePascals, path.breaksPascals, resolution, [&](double pressure) {
        const auto point = occupiedPoint(path.isentrope, pressure);
        return std::pair{point.specificVolumeCubicMetersPerKilogram, point.specificInternalEnergyJoulesPerKilogram};
    });
}

Profile matchMass(const Path& path, double massKilograms, double maximumPressurePascals, unsigned resolution) {
    double lower = 100.e9;
    double upper = maximumPressurePascals;
    double lowerMass = fromCenter(path, lower, resolution).back().massKilograms;
    double upperMass = fromCenter(path, upper, resolution).back().massKilograms;
    if (!(lowerMass < massKilograms && massKilograms < upperMass)) {
        throw std::runtime_error(std::format("Target {} kg outside [{}, {}] kg at [{}, {}] Pa", massKilograms,
                                             lowerMass, upperMass, lower, upper));
    }
    for (unsigned iteration = 0; iteration < 16; ++iteration) {
        const double trial = std::lerp(lower, upper, (massKilograms - lowerMass) / (upperMass - lowerMass));
        auto result = fromCenter(path, trial, resolution);
        const double mass = result.back().massKilograms;
        if (std::abs(mass - massKilograms) < 1.e-11 * massKilograms) {
            return result;
        }
        if (mass > massKilograms) {
            upperMass = mass;
            upper = trial;
        } else {
            lowerMass = mass;
            lower = trial;
        }
    }
    throw std::runtime_error(
        std::format("Failed to bracket {} kg more closely than [{}, {}] Pa", massKilograms, lower, upper));
}
} // namespace derivean::simulation::test::initialReference
