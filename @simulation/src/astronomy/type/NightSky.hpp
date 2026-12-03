#pragma once

#include "astronomy/type/Aurora.hpp"
#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::astronomy {

// Decorative Solar System planet (Mercury through Neptune) at one instant.
// Directions are geocentric unit vectors in Earth's ECEF frame.
struct PlanetBody {
    uint8_t id{};              // 0=Mercury, 1=Venus, 2=Mars, 3=Jupiter, 4=Saturn, 5=Uranus, 6=Neptune
    geometry::Vec3 dir;                  // unit vector from Earth toward planet (ECEF)
    double distanceAu{};       // geocentric distance (AU)
    double magnitude{};        // apparent visual magnitude V (Mallama & Hilton 2018)
    double bv{};               // Johnson B-V colour index
};

// Decorative comet (known periodic or statistical long-period) at one instant.
struct CometBody {
    uint8_t id{};              // 0..3 periodic, >= 100 statistical long-period
    geometry::Vec3 dir;                  // unit vector from Earth toward coma (ECEF)
    geometry::Vec3 ionTailDir;           // unit vector along straight anti-solar ion tail (ECEF)
    geometry::Vec3 dustTailDir;          // unit vector along curved dust tail lagging orbit (ECEF)
    double magnitude{};        // apparent total visual magnitude
    double tailRad{};          // apparent angular tail scale (rad)
};

// Active annual meteor shower from the IMO calendar at Earth's current solar longitude.
struct MeteorShowerState {
    uint8_t id{};              // index into IMO shower table
    geometry::Vec3 radiantDir;           // unit vector toward radiant (ECEF)
    double zhr{};              // current zenithal hourly rate (meteors/hr at zenith, lm=6.5)
    double speedKmS{};         // atmospheric entry speed (km/s)
    double popIndex{};         // IMO magnitude population index r
};

// Complete night-sky astronomical state derived from S2's Sky & Instant.
struct NightSkyState {
    // J2000 equatorial axes (+X vernal equinox, +Y RA=6h, +Z north celestial pole) expressed in ECEF.
    // Includes both S2 sidereal rotation and axial precession so the pole star drifts over deep time.
    geometry::Vec3 j2000X, j2000Y, j2000Z;
    // Direction of Earth's orbital motion (antapex/apex) in ECEF: sporadic meteors peak near apex after midnight.
    geometry::Vec3 earthApex;
    // Moon physical lighting & eclipse state (from S2 Sky).
    geometry::Vec3 moonSunward;          // unit direction from Moon toward Sun (ECEF)
    double moonIllumination{}; // [0, 1] illuminated disc fraction
    double moonAngularRadius{};// rad
    double lunarEclipsePenumbra{};
    double lunarEclipseUmbra{};
    double solarEclipseCoverage{}; // [0, 1] fraction of Sun covered by Moon at observer
    double meanSunLongitude{}; // rad, mean ecliptic longitude of Sun (drives annual showers)

    std::array<PlanetBody, 7> planets;
    std::vector<CometBody> comets;
    std::vector<MeteorShowerState> showers;
    AuroraState aurora;
};

} // namespace derivean::astronomy
