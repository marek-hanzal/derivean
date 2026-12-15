#include "planetary-light/fn/Evaluate.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <limits>

namespace derivean::engine::planetaryLight {

std::expected<PlanetaryLight, std::string> evaluateAt(const simulation::time::ExactSeconds& elapsedSeconds) {
    namespace astronomy = simulation::astronomy;
    if (elapsedSeconds < simulation::time::ExactSeconds{0}) {
        return std::unexpected("Astronomy needs a finite nonnegative physical instant");
    }
    const auto clock = elapsedSeconds.toSimulationClock();
    if (!std::isfinite(clock.epochSeconds) || !std::isfinite(clock.localSeconds)) {
        return std::unexpected("Astronomy needs a finite physical clock");
    }
    static const auto scenario = astronomy::makeInitialOrbitConfiguration();
    const auto planet = astronomy::evaluatePlanetaryAstronomy(scenario, clock);
    const double distance = planet.sunDistanceMeters;
    const double irradiance =
        astronomy::solarIrradianceAtDistance(planet.referenceSolarIrradianceWattsPerSquareMeter, distance);
    // Unified Y-up planet-fixed frame (+Y North Pole, +X Prime Meridian, -Z +90 deg East).
    const world::Vector3Double towardStar{planet.sunDirectionUnit.coordinateX, planet.sunDirectionUnit.coordinateY,
                                          planet.sunDirectionUnit.coordinateZ};
    if (!(distance > astronomy::nominalSolarRadiusMeters) || !std::isfinite(distance) || !(irradiance > 0.0) ||
        !std::isfinite(irradiance) ||
        !(std::abs(world::computeVectorLengthSquared(towardStar) - 1.0) <=
          16.0 * std::numeric_limits<double>::epsilon())) {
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
