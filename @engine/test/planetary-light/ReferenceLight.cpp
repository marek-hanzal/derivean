#include "planetary-light/ReferenceLight.hpp"
#include <boost/math/constants/constants.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <cstdint>

namespace derivean::engine::test {
namespace {
using Number = boost::multiprecision::number<boost::multiprecision::cpp_dec_float<50>, boost::multiprecision::et_off>;
constexpr std::int64_t horizon = 4'568'000'000LL * 31'557'600;

// Integrate the circular angular momentum budget directly. The prescribed trajectory stays on
// the free branch over the tested span. Radius^(13/2) is affine, so its 1/13 power has this primitive.
Number angle(const Number& elapsed) {
    const Number earth(5.9722e24);
    const Number moon(7.342e22);
    const Number distance(384'400'000);
    const Number rate = earth * moon * sqrt(Number(6.67430e-11) * distance / (earth + moon)) / Number(8.034e37);
    const Number start = sqrt(25'484'000 / distance);
    const Number slope = (1 - pow(start, 13)) / horizon;
    const Number endPower = pow(start, 13) + elapsed * slope;
    const Number integral = 13 * (pow(endPower, Number(14) / 13) - pow(start, 14)) / (14 * slope);
    return Number(7.2921159e-5) * elapsed + rate * (elapsed - integral);
}
} // namespace

planetaryLight::PlanetaryLight referenceLight(const simulation::time::ExactSeconds& elapsedSeconds) {
    const Number elapsed = Number(numerator(elapsedSeconds).str()) / Number(denominator(elapsedSeconds).str());
    const Number& halfTurn = boost::math::constants::pi<Number>();
    // La2004 INSOLN -40000 and INSOLP 0 kyr. Anchor the *true* solstice on the modern ellipse,
    // propagate backwards, then solve for the Cartesian orbital vector by fixed point iteration.
    const Number modernEccentricity(0.01670236225492288);
    const Number modernPerihelion(1.796256991128036);
    const Number solsticeAnomaly = halfTurn / 2 - modernPerihelion;
    const Number eccentricAnomaly =
        2 * atan(sqrt((1 - modernEccentricity) / (1 + modernEccentricity)) * tan(solsticeAnomaly / 2));
    const Number origin = eccentricAnomaly - modernEccentricity * sin(eccentricAnomaly) + modernPerihelion;
    const bool ancient = elapsed < horizon - 40'000'000LL * 31'557'600LL;
    const Number eccentricity = ancient ? Number(0.02682647819556797) : modernEccentricity;
    const Number tilt = ancient ? Number(0.3934413278085904) : Number(0.4090928042223415);
    const Number perihelion = ancient ? Number(0.9317002207465901) : modernPerihelion;
    const Number period(365.2422 * 86400.);
    const Number mean = origin + 2 * halfTurn * fmod(elapsed - horizon, period) / period - perihelion;
    Number anomaly = mean;
    for (int iteration = 0; iteration < 16; ++iteration) {
        anomaly = mean + eccentricity * sin(anomaly);
    }
    const Number along = cos(anomaly) - eccentricity;
    const Number across = sqrt(1 - eccentricity * eccentricity) * sin(anomaly);
    const Number radius = sqrt(along * along + across * across);
    const Number spring = -(along * cos(perihelion) - across * sin(perihelion)) / radius;
    const Number summer = -(along * sin(perihelion) + across * cos(perihelion)) / radius;
    const Number spin = angle(elapsed);
    const Number equator = summer * cos(tilt);
    const Number flux = 1361 / ((1 + Number(2) / 5 * (1 - elapsed / horizon)) * radius * radius);
    return {{double(spring * cos(spin) + equator * sin(spin)), double(equator * cos(spin) - spring * sin(spin)),
             double(summer * sin(tilt))},
            double(radius * 149'597'870'700LL),
            double(flux)};
}
} // namespace derivean::engine::test
