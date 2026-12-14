#include "LayerChecks.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "moving-contact/fn/SweptContact.hpp"

namespace derivean::simulation::test::motionReference::layers {
namespace {
void checkEarlyImpact(double heightMeters) {
    world::moving::CornerPaths paths;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const double coordinateX = corner == 1 ? 1 : 0;
        const double coordinateY = corner == 2 ? 1 : 0;
        paths[corner].fill({coordinateX, coordinateY, corner == 3 ? -1. : 0.});
        paths[corner + 4] = {Vector3Double{coordinateX, coordinateY, corner == 3 ? 1. : heightMeters},
                             Vector3Double{coordinateX, coordinateY, corner == 3 ? 0. : -1.}};
    }
    const auto event = world::moving::sweptContact(paths, false);
    const auto label = std::format("early impact at initial gap {} m", heightMeters);
    if (heightMeters == std::numeric_limits<double>::denorm_min()) {
        require(!event && event.error().find("below binary64 range") != std::string::npos,
                "a positive contact time smaller than one subnormal must not become an initial contact");
        return;
    }
    const auto hit = checked(event, label);
    require(hit.has_value(), label);
    // h - (1+h)s = 0. For the powers of two below, h² is less than one spacing below h.
    const auto height = world::rationalCoordinate(heightMeters);
    require(hit->sampleFraction == height / (1 + height) && hit->secondOffsetMeters == world::ExactPosition{},
            std::format("{} has incorrect secant {} or nonzero residual", label, hit->sampleFraction.str()));
    compare(hit->timeFraction, std::nextafter(heightMeters, 0.), 0, label);
}

void checkPersistentVertex(double initialHeightMeters) {
    // The origin is shared. The moving face has z = -5 s x and its area acquires a factor (1+s).
    // For height 4 m the other vertex touches its interior at s = 2/5, then recedes.
    world::moving::CornerPaths paths{};
    paths[1] = {Vector3Double{4, 0, 0}, Vector3Double{4, 0, -20}};
    paths[2] = {Vector3Double{0, 1, 0}, Vector3Double{0, 2, 0}};
    paths[3].fill({0, 0, -1});
    paths[5] = {Vector3Double{0, 0.25, initialHeightMeters}, Vector3Double{5, 0.25, -16}};
    paths[6].fill({0, 1, 1});
    paths[7].fill({-1, 0, 8});
    for (bool connected : {false, true}) {
        const auto label =
            std::format("persistent vertex at initial height {} m, connected {}", initialHeightMeters, connected);
        const auto hit = checked(world::moving::sweptContact(paths, connected), label);
        if (initialHeightMeters >= 4) {
            require(!hit, label);
            continue;
        }
        require(hit.has_value(), label);
        const auto gapSign = [&](double fraction) {
            const auto time = world::rationalCoordinate(fraction);
            const boost::multiprecision::cpp_rational offset = 5 * time - 2;
            const boost::multiprecision::cpp_rational height =
                offset * offset + (1 - time) * (world::rationalCoordinate(initialHeightMeters) - 4);
            return height.sign();
        };
        require(hit->timeFraction < 0.4 && gapSign(hit->timeFraction) > 0 &&
                    gapSign(std::nextafter(hit->timeFraction, 1.)) < 0,
                std::format("{} did not bracket the first crossing at {}", label, hit->timeFraction));
    }
}
} // namespace

void checkBoostContact() {
    for (double gap : {0x1p-75, 0x1p-76, 0x1p-1073, 0x1p-1074}) {
        checkEarlyImpact(gap);
    }
    for (double height : {std::nextafter(4., 3.), 4., std::nextafter(4., 5.)}) {
        checkPersistentVertex(height);
    }
}
} // namespace derivean::simulation::test::motionReference::layers
