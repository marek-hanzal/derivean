#include "lava-routing/fn/RouteLava.hpp"

#include "lava-spreading/fn/LavaVelocity.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::planet {

std::optional<double> routeLava(const LavaPulse& pulse, std::span<LavaFace> faces, double bedMeters,
                                double mobileMeters, double distanceMeters, double faceWidthOverAreaPerMeter) noexcept {
    const double gravity = pulse.gravityMetersPerSecondSquared;
    const double density = pulse.densityKilogramsPerCubicMeter;
    const double viscosity = pulse.viscosityPascalSeconds;
    const double exposure = faceWidthOverAreaPerMeter * pulse.durationSeconds;
    if (faces.empty() ||
        !(mobileMeters >= 0. && std::isfinite(mobileMeters) && std::isfinite(bedMeters) && distanceMeters > 0. &&
          gravity > 0. && density > 0. && viscosity > 0. && exposure >= 0. && std::isfinite(exposure))) {
        return {};
    }
    double pond = mobileMeters;
    for (auto& face : faces) {
        if (!std::isfinite(face.receivingHeightMeters)) {
            return {};
        }
        face.velocityMetersPerSecond = 0.;
        face.fluxSquareMetersPerSecond = 0.;
        pond = std::min(pond, std::max(0., face.receivingHeightMeters - bedMeters));
    }
    if (pond == mobileMeters || exposure == 0.) {
        return mobileMeters;
    }

    // One backward Euler step for the burst. Solve for depth ABOVE the
    // lowest sill, to keep a small overflow accurate even on a steep bed.
    const double supplied = mobileMeters - pond;
    double lower = 0., upper = supplied;
    double depth = supplied;
    const double drag = 3. * viscosity * distanceMeters / density;
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        double flux = 0., slope = 0.;
        for (auto& face : faces) {
            const double fall = bedMeters - face.receivingHeightMeters;
            const double film = depth - (std::max(0., -fall) - pond);
            if (film <= 0.) {
                face.velocityMetersPerSecond = 0.;
                face.fluxSquareMetersPerSecond = 0.;
                continue;
            }
            const double head = film + std::max(0., fall);
            const auto speed =
                lavaVelocityMetersPerSecond(film, distanceMeters, head, gravity, density, viscosity, false);
            if (!speed) {
                return {};
            }
            face.velocityMetersPerSecond = *speed;
            face.fluxSquareMetersPerSecond = film * *speed;
            flux += face.fluxSquareMetersPerSecond;
            // Implicit differentiation of v²/2 + drag*v/h² = g * head.
            const double resistance = drag / (film * film);
            slope += *speed + (gravity * film + 2. * resistance * *speed) / (*speed + resistance);
        }
        const double residual = depth + exposure * flux - supplied;
        if (!std::isfinite(residual) || !std::isfinite(slope)) {
            return {};
        }
        // Fluxes below are normalized before allocating integer counts.
        // Control the scalar volume residual to a trillionth of the supply.
        if (std::abs(residual) <= 1.e-12 * supplied) {
            return pond + depth;
        }
        if (residual > 0.) {
            upper = depth;
        } else {
            lower = depth;
        }
        const double trial = depth - residual / (1. + exposure * slope);
        const double next = trial > lower && trial < upper ? trial : std::midpoint(lower, upper);
        if (next == depth || next == lower || next == upper) {
            return pond + depth;
        }
        depth = next;
    }
    return {};
}

} // namespace derivean::simulation::planet
