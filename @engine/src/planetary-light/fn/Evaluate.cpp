#include "planetary-light/fn/Evaluate.hpp"
#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
#include <limits>

namespace derivean::engine::planetaryLight {
std::expected<PlanetaryLight, std::string> evaluateAt(const simulation::time::ExactSeconds& elapsedSeconds) {
    namespace astronomy = simulation::astronomy;
    const double epochSeconds = world::roundRatioToBinary64(numerator(elapsedSeconds), denominator(elapsedSeconds));
    if (elapsedSeconds < 0 || !std::isfinite(epochSeconds)) {
        return std::unexpected("Astronomy needs a finite nonnegative physical instant");
    }
    // Subtract the rounded epoch in rational arithmetic. A single binary64 time at the
    // December solstice would erase up to 16 seconds of Day Time on either side.
    const auto remainder = elapsedSeconds - simulation::time::ExactSeconds{world::rationalCoordinate(epochSeconds)};
    const simulation::time::SimulationClock clock{
        epochSeconds, world::roundRatioToBinary64(numerator(remainder), denominator(remainder))};
    static const auto scenario = astronomy::makeInitialOrbitConfiguration();
    const auto planet = astronomy::evaluatePlanetaryAstronomy(scenario, clock);
    const auto distance = planet.sunDistanceMeters;
    const auto irradiance =
        astronomy::solarIrradianceAtDistance(planet.referenceSolarIrradianceWattsPerSquareMeter, distance);
    // A proper rotation from astronomy's +Y pole and -Z east to the globe's +Z pole and +Y east.
    // The scenario already applies spin. See docs/planetary-light.md.
    const auto [prime, north, west] = planet.sunDirectionUnit;
    const world::Vector3Double towardStar{prime, -west, north};
    if (!(distance > astronomy::nominalSolarRadiusMeters) || !std::isfinite(distance) || !(irradiance > 0) ||
        !std::isfinite(irradiance) ||
        !(std::abs(world::computeVectorLengthSquared(towardStar) - 1) <= 16 * std::numeric_limits<double>::epsilon())) {
        return std::unexpected("Stellar geometry outside the representable scenario");
    }
    return PlanetaryLight{towardStar, distance, irradiance};
}

std::expected<Sample, std::string> evaluate(const planetRun::Revision& revision) {
    if (!revision.runIdentity || !revision.revision || !simulation::time::validateSampleTime(revision.time)) {
        return std::unexpected("Planetary light requires a run, a matter revision and a valid sample clock");
    }
    const auto light = evaluateAt(revision.time.elapsedSeconds);
    if (!light) {
        return std::unexpected(light.error());
    }
    return Sample{revision, *light};
}
} // namespace derivean::engine::planetaryLight
